
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include <zlib.h>
#include <unistd.h>

namespace fs=std::filesystem;
using Position=std::int32_t;
using Combined=std::uint32_t;

template<class T>
void write(const fs::path& file,const std::vector<T>& values) {
    std::ofstream s(file,std::ios::binary);
    if(!s.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(T)))
        throw std::runtime_error("Cannot write the packed chromosome data.");
}

int get_num(std::string_view s) {
    int x;
    auto p=std::from_chars(s.begin(),s.end(),x);
    if(p.ec!=std::errc{} || p.ptr!=s.end()) throw std::runtime_error("Invalid numeric input field.");
    return x;
}

std::string_view field(const char*& start) {
    const char* next=std::strchr(start,'\t');
    if(next==nullptr) throw std::runtime_error("Invalid Bismark CpG record.");
    auto s=std::string_view(start,next-start);
    start=next+1;
    return s;
}

int main(int argc,char** argv) {
    if(argc!=3) return 1;
    try {
        const fs::path dir=argv[1];
        fs::create_directories(dir);
        const int sample=get_num(argv[2]);
        auto f=gzdopen(dup(STDIN_FILENO),"rb");
        if(!f||gzbuffer(f,1<<20)!=0) throw std::runtime_error("Cannot open compressed CpG report.");
        std::vector<Position> positions;
        std::vector<Combined> counts;
        std::vector<int> done(23,0);
        std::vector<std::uint64_t> checks(23,0);
        char buffer[256];
        int chr=0;
        Position pos=0;
        int nc=0,mc=0;
        auto append=[&] {
            if(pos==0) return;
            if(nc<0||mc<0||nc>65535||mc>nc||(!positions.empty()&&positions.back()>=pos))
                throw std::runtime_error("Invalid sorted strand-collapsed CpG count.");
            positions.push_back(pos);
            counts.push_back((static_cast<Combined>(nc)<<16)|static_cast<Combined>(mc));
            pos=0; nc=0; mc=0;
        };
        auto flush=[&] {
            if(chr==0) return;
            if(done[chr]!=0) throw std::runtime_error("A chromosome occurs in separate blocks.");
            append();
            auto label="chr"+std::to_string(chr);
            write(dir/(label+".pos"),positions);
            write(dir/(label+".pair"),counts);
            done[chr]=static_cast<int>(positions.size());
            std::uint64_t hash=1469598103934665603ULL;
            for(auto p : positions) { hash^=static_cast<std::uint64_t>(p); hash*=1099511628211ULL; }
            checks[chr]=hash;
            positions.clear(); counts.clear();
        };
        std::uint64_t raw=0;
        while(gzgets(f,buffer,sizeof buffer)) {
            ++raw;
            const char* text=buffer;
            std::string_view name=field(text);
            if(name.size()<4||name.substr(0,3)!="chr") throw std::runtime_error("Invalid chromosome name.");
            int id=get_num(name.substr(3));
            if(id<1||id>22) throw std::runtime_error("Non-autosomal input in the all-group autosomal reports.");
            if(id!=chr) { flush(); chr=id; }
            Position here=get_num(field(text));
            auto strand=field(text);
            if(strand!="-" && strand!="+") throw std::runtime_error("Invalid strand in CpG report.");
            if(strand=="-") --here;
            const int m=get_num(field(text));
            const int u=get_num(field(text));
            if(field(text)!="CG") throw std::runtime_error("Non-CpG record in CpG input.");
            if(here!=pos) { append(); pos=here; }
            mc+=m; nc+=m+u;
        }
        if(!gzeof(f)||gzclose(f)!=Z_OK) throw std::runtime_error("Incomplete gzip stream.");
        flush();
        if(std::count(done.begin()+1,done.end(),0)) throw std::runtime_error("Some autosomal reports are missing.");
        std::ofstream manifest(dir/"loci.ready");
        for(int i=1;i<=22;++i) manifest<<i<<'\t'<<done[i]<<'\t'<<checks[i]<<'\n';
        manifest.close();
        std::cout<<"Sample index "<<sample<<": "<<raw<<" CpG-strand records read.\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}

