
#define main scan_entry
#include "dss_scan.cpp"
#undef main
#include <charconv>
#include <string_view>
#include <cerrno>
#include <unistd.h>

constexpr int lookup_n=300;

std::string numeric(Count coverage,Count methylated) {
    if(coverage==0) return "NA";
    char buffer[64];
    auto p=std::to_chars(buffer,buffer+sizeof buffer,static_cast<double>(methylated)/coverage,std::chars_format::general,15);
    if(p.ec!=std::errc{}) throw std::runtime_error("Could not convert a methylation proportion.");
    return {buffer,p.ptr};
}

const std::vector<std::string> ratios=[] {
    std::vector<std::string> r(triangular(lookup_n+1));
    for(int n=0;n<=lookup_n;++n) for(int m=0;m<=n;++m) r[triangular(n)+m]=numeric(n,m);
    return r;
}();

int main(int argc,char** argv) {
    try {
        if(argc!=3) throw std::runtime_error("Usage: emit_metilene_tsv group_directory label_index");
        fs::path root=argv[1];
        int idx=std::stoi(argv[2]);
        const auto meta=read_design(root/"design.tsv");
        const auto n=meta.size();
        std::string line="chr\tpos";
        for(std::size_t s=0;s<n;++s) line+=(meta[s].exposed[idx]?"\tGDM_":"\tControl_")+std::to_string(s+1);
        line+='\n';
        std::cout<<line;
        std::string buffer;
        buffer.reserve(8*1024*1024+16384);
        for(int i=1;i<=22;++i) {
            const std::string chr="chr"+std::to_string(i);
            const Data d(root/chr,static_cast<int>(n));
            const auto start=chr+"\t";
            for(std::size_t j=0;j<d.pos.size();++j) {
                buffer+=start;
                char loc[20];
                const auto p=std::to_chars(loc,loc+sizeof loc,d.pos[j]);
                buffer.append(loc,p.ptr-loc);
                for(std::size_t s=0;s<n;++s) {
                    const auto index=n*j+s;
                    const auto N=d.coverage[index], Y=d.methylated[index];
                    buffer+='\t';
                    buffer+=(N<=lookup_n?ratios[triangular(N)+Y]:numeric(N,Y));
                }
                buffer+='\n';
                if(buffer.size()>8*1024*1024) {
                    std::cout.write(buffer.data(),buffer.size());
                    if(!std::cout) throw std::runtime_error("Incomplete methylation TSV stream.");
                    buffer.clear();
                }
            }
        }
        std::cout.write(buffer.data(),buffer.size());
        if(!std::cout) throw std::runtime_error("Incomplete methylation TSV stream.");
    } catch(const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

