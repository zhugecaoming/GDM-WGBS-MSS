
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fs = std::filesystem;
constexpr int max_samples = 60;
constexpr int max_covariates = 5;
constexpr int max_terms = 15;
constexpr int cached_depth = 512;
constexpr double z_threshold = 2.5758293035489004; // qnorm(.995)
using Index = std::int32_t;
using Count = std::uint16_t;
using Covariates = std::array<double, max_covariates>;

template<class T>
class ReadOnlyFile {
public:
    explicit ReadOnlyFile(const fs::path& path) {
        const auto bytes=fs::file_size(path);
        if (bytes==0 || bytes%sizeof(T)) throw std::runtime_error("Bad data length for "+path.string());
        std::ifstream input(path,std::ios::binary);
        if (!input) throw std::runtime_error("Cannot open "+path.string());
        data_.resize(bytes/sizeof(T));
        constexpr std::size_t block=16*1024*1024;
        for (std::size_t offset=0; offset<bytes; offset+=block) {
            const auto amount=std::min<std::size_t>(block,bytes-offset);
            if (!input.read(reinterpret_cast<char*>(data_.data())+offset,amount))
                throw std::runtime_error("Incomplete read from "+path.string());
        }
    }
    const T* begin() const { return data_.data(); }
    const T* end() const { return data_.data()+data_.size(); }
    std::size_t size() const { return data_.size(); }
    T operator[](std::size_t i) const { return data_[i]; }
private:
    std::vector<T> data_;
};

constexpr int triangular(int row) { return row * (row + 1) / 2; }

double angle(Count coverage, Count methylated) {
    return std::asin(2 * (methylated + .1) / (coverage + .2) - 1);
}

const std::vector<double> angle_table = []{
    std::vector<double> result(triangular(cached_depth+1));
    for (int n = 0; n <= cached_depth; ++n)
        for (int y = 0; y <= n; ++y) result[triangular(n)+y] = angle(n,y);
    return result;
}();

void transform(const Count* coverage, const Count* methylated, int ns, double* z) {
    for (int i = 0; i < ns; ++i) {
        Count n = coverage[i];
        Count y = methylated[i];
        z[i] = n <= cached_depth ? angle_table[triangular(n)+y] : angle(n,y);
    }
}

struct Sample {
    double sex;
    double pc1;
    double pc2;
    std::array<double, 3> exposed;
};

struct Design {
    std::vector<Covariates> x;
    std::vector<std::array<double, max_terms>> outer;
    int p;

    Design(const std::vector<Sample>& samples, int run, bool include_sex) : p(include_sex ? 5 : 4) {
        for (const auto& s : samples) {
            Covariates values{1, s.exposed[run], s.pc1, s.pc2, s.sex};
            std::array<double, max_terms> products{};
            for (int r = 0; r < p; ++r)
                for (int c = 0; c <= r; ++c) products[triangular(r)+c] = values[r]*values[c];
            x.push_back(values);
            outer.push_back(products);
        }
    }
};

std::vector<Sample> read_design(const fs::path& path) {
    std::ifstream stream(path);
    std::string header;
    std::getline(stream, header);
    if (!stream || header.find("shuffle_2") == std::string::npos)
        throw std::runtime_error("Cannot read design " + path.string());
    std::vector<Sample> samples;
    Sample s{};
    int index;
    while (stream >> index >> s.sex >> s.pc1 >> s.pc2 >> s.exposed[0] >> s.exposed[1] >> s.exposed[2]) {
        if (index != static_cast<int>(samples.size()+1)) throw std::runtime_error("Bad design order.");
        samples.push_back(s);
    }
    if (samples.empty() || samples.size() > max_samples) throw std::runtime_error("Bad design size.");
    return samples;
}

template<int P>
bool factorize(double* matrix) {
    double largest = 0;
    for (int r=0; r<P; ++r) largest=std::max(largest,matrix[triangular(r)+r]);
    for (int r=0; r<P; ++r) {
        for (int c=0; c<=r; ++c) {
            double v=matrix[triangular(r)+c];
            for (int k=0; k<c; ++k) v-=matrix[triangular(r)+k]*matrix[triangular(c)+k];
            if (r==c) {
                if (!(v>largest*1e-13)) return false;
                matrix[triangular(r)+c]=std::sqrt(v);
            } else matrix[triangular(r)+c]=v/matrix[triangular(c)+c];
        }
    }
    return true;
}

template<int P>
void solve_cholesky(const double* matrix, double* rhs) {
    for (int r=0; r<P; ++r) {
        for (int c=0; c<r; ++c) rhs[r]-=matrix[triangular(r)+c]*rhs[c];
        rhs[r]/=matrix[triangular(r)+r];
    }
    for (int r=P-1; r>=0; --r) {
        for (int c=r+1; c<P; ++c) rhs[r]-=matrix[triangular(c)+r]*rhs[c];
        rhs[r]/=matrix[triangular(r)+r];
    }
}

template<int P>
double fit_wald(const Count* coverage,const double* z,const Design& design,int dropped=-1) {
    // DSS 2.54.0 DMLfit.oneCG, no smoothing. The degrees of freedom use the
    // design size before excluding observations with zero read coverage.
    constexpr int terms = P*(P+1)/2;
    constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    const int n_samples = static_cast<int>(design.x.size());
    const int n_design = n_samples - (dropped>=0);
    int used = 0;
    int total_minus_used = 0;
    double gram[terms]{};
    double beta[P]{};
    for (int i=0; i<n_samples; ++i) {
        if (i==dropped || coverage[i]==0) continue;
        ++used;
        const double w=coverage[i];
        total_minus_used += coverage[i]-1;
        for (int j=0; j<terms; ++j) gram[j]+=w*design.outer[i][j];
        const double yw=w*z[i];
        for (int j=0; j<P; ++j) beta[j]+=yw*design.x[i][j];
    }
    if (used<P+1 || !factorize<P>(gram)) return missing;
    solve_cholesky<P>(gram,beta);
    double error=0;
    for (int i=0; i<n_samples; ++i) {
        if (i==dropped || coverage[i]==0) continue;
        double residual=z[i];
        for (int j=0; j<P; ++j) residual-=beta[j]*design.x[i][j];
        error+=coverage[i]*residual*residual;
    }
    const double dof=n_design-P;
    const double unbounded_phi=(error-dof)*n_design/dof/total_minus_used;
    if (std::isnan(unbounded_phi)) return missing;
    const double phi=std::clamp(unbounded_phi,.001,.999);
    std::fill_n(gram,terms,0.0);
    std::fill_n(beta,P,0.0);
    for (int i=0; i<n_samples; ++i) {
        if (i==dropped || coverage[i]==0) continue;
        const double w=coverage[i]/(1+(coverage[i]-1)*phi);
        for (int j=0; j<terms; ++j) gram[j]+=w*design.outer[i][j];
        const double yw=w*z[i];
        for (int j=0; j<P; ++j) beta[j]+=yw*design.x[i][j];
    }
    if (!factorize<P>(gram)) return missing;
    solve_cholesky<P>(gram,beta);
    double inv[P]{};
    inv[1]=1;
    double var=0;
    for (int r=1; r<P; ++r) {
        for (int c=1; c<r; ++c) inv[r]-=gram[triangular(r)+c]*inv[c];
        inv[r]/=gram[triangular(r)+r];
        var+=inv[r]*inv[r];
    }
    return beta[1]/std::sqrt(var);
}

struct Region {
    Index start;
    Index end;
    int n_cpg;
    int n_nominal;
    double area;
};

std::vector<Region> call_regions(const Index* position,const double* z,std::size_t count) {
    // DSS callDMR caps dis.merge at minlen (50 bp for this workflow).
    // Consecutive significant CpGs stay in one run within a 5-kb segment.
    std::vector<Region> regions;
    Region current{};
    Index prior_position=0;
    std::size_t num_valid=0;
    std::size_t first_index=0,last_index=0;
    long double prefix=0,before=0;
    auto emit=[&] {
        if (current.n_nominal && current.end-current.start+1>50 &&
            current.n_cpg>3 && 2*current.n_nominal>current.n_cpg)
            regions.push_back(current);
        current.n_nominal=0;
    };
    for (std::size_t i=0; i<count; ++i) {
        if (!std::isfinite(z[i])) continue;
        ++num_valid;
        if (position[i]-prior_position>5000) emit();
        prior_position=position[i];
        if (std::abs(z[i])>z_threshold) {
            if (current.n_nominal && last_index+1 != num_valid && position[i]-current.end>50) emit();
            if (!current.n_nominal) {
                current.start=position[i];
                first_index=num_valid;
                before=prefix;
            }
            current.end=position[i];
            current.n_cpg=static_cast<int>(num_valid-first_index+1);
            ++current.n_nominal;
            last_index=num_valid;
            current.area=static_cast<double>(prefix+z[i]-before);
        }
        prefix+=z[i];
    }
    emit();
    return regions;
}

bool reciprocal_match(const Region& a,const Region& b) {
    const Index overlap = std::min(a.end,b.end)-std::max(a.start,b.start)+1;
    return overlap>0 && 2*overlap>=a.end-a.start+1 && 2*overlap>=b.end-b.start+1;
}

struct Data {
    ReadOnlyFile<Index> pos;
    ReadOnlyFile<Count> coverage;
    ReadOnlyFile<Count> methylated;
    int n;
    Data(const fs::path& base, int samples)
        : pos(base.string()+".pos"),coverage(base.string()+".N"),methylated(base.string()+".Y"),n(samples) {
        if (coverage.size()!=pos.size()*n || methylated.size()!=coverage.size())
            throw std::runtime_error("Inconsistent chromosome file size for "+base.string());
    }
};

int loo_count(const Region& candidate,const Data& data,const Design& design) {
    constexpr Index margin=2000;
    const auto low=std::lower_bound(data.pos.begin(),data.pos.end(),candidate.start-margin);
    const auto high=std::upper_bound(low,data.pos.end(),candidate.end+margin);
    const auto length=static_cast<std::size_t>(high-low);
    const auto offset=static_cast<std::size_t>(low-data.pos.begin());
    std::vector<double> z(length*data.n);
    for (std::size_t i=0; i<length; ++i) {
        const auto k=(offset+i)*data.n;
        transform(data.coverage.begin()+k,data.methylated.begin()+k,data.n,z.data()+i*data.n);
    }
    int recovered=0;
    std::vector<double> stat(length);
    for (int drop=0; drop<data.n; ++drop) {
        for (std::size_t i=0; i<length; ++i) {
            const auto k=(offset+i)*data.n;
            stat[i]=design.p==4 ? fit_wald<4>(data.coverage.begin()+k,z.data()+i*data.n,design,drop)
                                 : fit_wald<5>(data.coverage.begin()+k,z.data()+i*data.n,design,drop);
        }
        const auto called=call_regions(low,stat.data(),length);
        if (std::any_of(called.begin(),called.end(),[&](const Region& r){ return reciprocal_match(candidate,r); }))
            ++recovered;
    }
    return recovered;
}

void chromosome(const fs::path& group,const std::string& chr,int first=0,int last=3) {
    const auto m=read_design(group/"design.tsv");
    const int n=static_cast<int>(m.size());
    const Data data(group/chr,n);
    const int sites=static_cast<int>(data.pos.size());
    const std::array<Design,3> designs{Design(m,0,false),Design(m,1,false),Design(m,2,false)};
    // The archived local LOO fit added offspring sex in the overall stratum.
    const bool adjust_sex_for_loo = group.filename()=="Overall";
    const std::array<Design,3> loo_designs{Design(m,0,adjust_sex_for_loo),
                                          Design(m,1,adjust_sex_for_loo),
                                          Design(m,2,adjust_sex_for_loo)};
    const std::array<std::string,3> runs{"observed","shuffle_1","shuffle_2"};
    std::array<std::vector<double>,3> z;
    for(int i=first;i<last;++i) z[i].resize(sites);
    #pragma omp parallel for schedule(static)
    for (int i=0; i<sites; ++i) {
        const std::size_t k=static_cast<std::size_t>(i)*n;
        double angles[max_samples];
        transform(data.coverage.begin()+k,data.methylated.begin()+k,n,angles);
        for (int r=first; r<last; ++r) z[r][i]=fit_wald<4>(data.coverage.begin()+k,angles,designs[r]);
    }

    const fs::path partial=group/(chr+".dmr.partial");
    std::ofstream out(partial);
    if (!out) throw std::runtime_error("Cannot open results file.");
    out << "run\tchr\tstart\tend\tn_cpg\tn_nominal\tarea_stat\trecovered\ttotal_loo\tstable\n";
    out << std::setprecision(16);
    std::ofstream check(group/(chr+".check.tsv"));
    check << std::setprecision(16) << "run\tchr\tposition\tstatistic\tp\n";
    std::ofstream summary(group/(chr+".counts.tsv"));
    summary << "run\tchr\tsites\tvalid\tnominal\tdss_candidates\tstable\n";
    for (int r=first; r<last; ++r) {
        const auto all=call_regions(data.pos.begin(), z[r].data(), sites);
        std::vector<int> recovered(all.size());
        #pragma omp parallel for schedule(dynamic)
        for (int i=0; i<static_cast<int>(all.size()); ++i) recovered[i]=loo_count(all[i],data,loo_designs[r]);
        int stable=0;
        for (std::size_t i=0; i<all.size(); ++i) {
            const auto& a=all[i];
            const bool ok=5*recovered[i]>4*n;
            stable+=ok;
            out << runs[r] << '\t' << chr << '\t' << a.start << '\t' << a.end << '\t' << a.n_cpg
                << '\t' << a.n_nominal << '\t' << a.area << '\t' << recovered[i] << '\t' << n << '\t' << ok << '\n';
        }
        for (int i=0; i<sites; i+=std::max(1,sites/50)) {
            const double zz=z[r][i];
            check << runs[r] << '\t' << chr << '\t' << data.pos[i] << '\t' << zz << '\t'
                  << std::erfc(std::abs(zz)/std::sqrt(2.0)) << '\n';
        }
        const int valid=std::count_if(z[r].begin(),z[r].end(),[](double zz){return std::isfinite(zz);});
        const int nominal=std::count_if(z[r].begin(),z[r].end(),[](double zz){return std::abs(zz)>z_threshold;});
        summary << runs[r] << '\t' << chr << '\t' << sites << '\t' << valid << '\t'
                << nominal << '\t' << all.size() << '\t' << stable << '\n';
        std::cout << group.filename().string() << ' ' << chr << ' ' << runs[r] << ' '
                  << valid << '/' << sites << " valid CpGs, " << all.size() << " DSS DMRs, "
                  << stable << " LOO stable\n";
    }
    out.close();
    check.close();
    summary.close();
    fs::rename(partial,group/(chr+".dmr.tsv"));
}

int main(int argc,char** argv) {
    try {
        if (argc!=4) throw std::runtime_error("Usage: dss_scan <group-dir> <chr> <label-index>");
        const int label=std::stoi(argv[3]);
        if(label<0||label>2) throw std::runtime_error("Label index out of range.");
        chromosome(argv[1],argv[2],label,label+1);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

