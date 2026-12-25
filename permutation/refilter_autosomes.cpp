
#define main scan_entry
#include "dss_scan.cpp"
#undef main

using Pair32=std::uint32_t;
using Bits=std::uint64_t;
struct CoverageRule {
    std::array<Bits,4> members{};
    std::array<int,4> required{};
};

int bit_count(Bits value) { return __builtin_popcountll(value); }

CoverageRule make_rule(const std::vector<Sample>& meta,const std::vector<int>& idx,
                       int label,bool sex_groups) {
    CoverageRule rule;
    for(std::size_t i=0;i<meta.size();++i) {
        const auto& x=meta[i];
        int k=static_cast<int>(x.exposed[label])+2*(sex_groups&&x.sex>0);
        rule.members[k]|=Bits(1)<<idx[i];
    }
    for(int i=0;i<4;++i) rule.required[i]=(3*bit_count(rule.members[i])+3)/4;
    return rule;
}

bool keep(Bits eligible,const CoverageRule& groups) {
    for(int i=0;i<4;++i)
        if(bit_count(eligible & groups.members[i])<groups.required[i]) return false;
    return true;
}

std::vector<int> read_order(const fs::path& file) {
    std::ifstream s(file);
    std::vector<int> out;
    std::string ignore_filename;
    int index;
    while(s>>index>>ignore_filename) {
        if(index<1||index>60||std::find(out.begin(),out.end(),index-1)!=out.end())
            throw std::runtime_error("Invalid sample order in "+file.string());
        out.push_back(index-1);
    }
    if(out.empty()) throw std::runtime_error("Missing subgroup input order.");
    return out;
}

template<class T>
void write_vector(const fs::path& file,const std::vector<T>& values) {
    std::ofstream s(file,std::ios::binary);
    if(!s.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(T)))
        throw std::runtime_error("Unable to write "+file.string());
}

std::string sample_stem(int i) {
    return "sample_"+std::string(i<9?"0":"")+std::to_string(i+1);
}

int main(int argc,char** argv) {
    try {
        if(argc!=3) throw std::runtime_error("Usage: refilter_autosomes native_root chr");
        fs::path root=argv[1];
        const std::string chr=argv[2];
        auto raw=root/"raw_cpg";
        ReadOnlyFile<Index> ref(raw/"sample_01"/(chr+".pos"));
        std::vector<std::vector<Pair32>> counts;
        for(int i=0;i<60;++i) {
            auto name=raw/sample_stem(i)/(chr+".pair");
            ReadOnlyFile<Pair32> source(name);
            auto alternate=raw/sample_stem(i);
            if(fs::exists(alternate/(chr+".pos"))) {
                ReadOnlyFile<Index> coords(alternate/(chr+".pos"));
                if(coords.size()!=source.size()) throw std::runtime_error("Incorrect coordinates for the alternate vector.");
                if(std::equal(coords.begin(),coords.end(),ref.begin(),ref.end())) {
                    counts.emplace_back(source.begin(),source.end());
                    continue;
                }
                std::vector<Pair32> full(ref.size(),0);
                std::size_t j=0;
                for(std::size_t k=0;k<coords.size();++k) {
                    while(j<ref.size()&&ref[j]<coords[k]) ++j;
                    if(j==ref.size()||ref[j]!=coords[k]) throw std::runtime_error("A secondary source locus is outside the reference set.");
                    full[j]=source[k];
                }
                counts.push_back(std::move(full));
            } else {
                if(source.size()!=ref.size()) throw std::runtime_error("Inconsistent count vector "+name.string());
                counts.emplace_back(source.begin(),source.end());
            }
        }
        const auto P=ref.size();
        std::vector<Bits> covered(P,0);
        for(int s=0;s<60;++s) {
            const auto bit=Bits(1)<<s;
            for(std::size_t j=0;j<P;++j) if(counts[s][j]>>16) covered[j]|=bit;
        }
        for(std::string group:{"Overall","Boys","Girls"}) {
            const auto archive=root/group;
            ReadOnlyFile<Index> original(archive/(chr+".pos"));
            const auto meta=read_design(archive/"design.tsv");
            const auto index=read_order(archive/"raw_ids.tsv");
            if(index.size()!=meta.size()) throw std::runtime_error("ColData sample order differs.");
            std::vector<Index> observed;
            const auto obs_rule=make_rule(meta,index,0,group=="Overall");
            for(std::size_t j=0;j<P;++j)
                if(keep(covered[j],obs_rule)) observed.push_back(ref[j]);
            if(observed.size()!=original.size()||!std::equal(observed.begin(),observed.end(),original.begin())) {
                std::size_t in_common=0;
                auto a=observed.begin();
                auto b=original.begin();
                while(a!=observed.end()&&b!=original.end()) {
                    if(*a==*b){++in_common;++a;++b;}
                    else if(*a<*b)++a;
                    else ++b;
                }
                std::cerr<<group<<" "<<chr<<" observed raw-pass="<<observed.size()
                         <<" archive="<<original.size()<<" shared="<<in_common<<'\n';
                throw std::runtime_error("Observed-label coverage filtering did not reproduce archive.");
            }
            const std::size_t n=index.size();
            for(int label=1;label<=2;++label) {
                auto dest=root/"coverage_rerun"/("shuffle_"+std::to_string(label))/group;
                fs::create_directories(dest);
                auto dest_design=dest/"design.tsv";
                if(!fs::exists(dest_design)) fs::copy_file(archive/"design.tsv",dest_design);
                const auto rule=make_rule(meta,index,label,group=="Overall");
                std::vector<Index> pos;
                std::vector<std::size_t> ids;
                for(std::size_t j=0;j<P;++j) if(keep(covered[j],rule)) {pos.push_back(ref[j]);ids.push_back(j);}
                std::vector<Count> y(ids.size()*n), nn(ids.size()*n);
                for(std::size_t j=0;j<ids.size();++j) {
                    const auto i=ids[j];
                    for(std::size_t s=0;s<n;++s) {
                        const auto read=counts[index[s]][i];
                        y[j*n+s]=static_cast<Count>(read&65535);
                        nn[j*n+s]=static_cast<Count>(read>>16);
                    }
                }
                write_vector(dest/(chr+".pos"),pos);
                write_vector(dest/(chr+".Y"),y);
                write_vector(dest/(chr+".N"),nn);
                std::vector<Index> keep_both;
                keep_both.reserve(std::min(pos.size(),original.size()));
                std::set_intersection(pos.begin(),pos.end(),original.begin(),original.end(),std::back_inserter(keep_both));
                std::ofstream qa(dest/(chr+".coverage.tsv"));
                qa<<"chr\tunfiltered\tobserved\tpermuted\tcommon\tleft_observed\tnew_permutation\n"
                  <<chr<<'\t'<<P<<'\t'<<original.size()<<'\t'<<pos.size()<<'\t'<<keep_both.size()
                  <<'\t'<<original.size()-keep_both.size()<<'\t'<<pos.size()-keep_both.size()<<'\n';
                qa.close();
                std::ofstream ready(dest/(chr+".ready"));
                ready<<pos.size()<<'\n';
            }
            if(chr=="chr21") {
                // Reconstruct independent count fixtures at deterministic retained CpGs.
                std::ofstream check(root/(group+"_raw_count_checks.tsv"));
                check<<"Index\tPosition\tCoverage\tMethylated\n";
                for(std::size_t j=0;j<original.size();j+=std::max<std::size_t>(1,original.size()/1000)) {
                    auto found=std::lower_bound(ref.begin(),ref.end(),original[j]);
                    for(std::size_t s=0;s<n;++s) {
                        auto x=counts[index[s]][found-ref.begin()];
                        check<<s+1<<'\t'<<*found<<'\t'<<(x>>16)<<'\t'<<(x&65535)<<'\n';
                    }
                }
            }
            std::cout<<group<<" "<<chr<<" observed mask matched exactly ("<<original.size()<<" CpGs)\n";
        }
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}

