#include <algorithm>
#include <vector>
#include <fstream>
#include <string>
#include <cassert>
#include <cstdint>
using namespace std;
template<class T> vector<T> load(string path){
 ifstream f(path,ios::binary|ios::ate);
 assert(f.good());
 vector<T> v(f.tellg()/sizeof(T));
 f.seekg(0);
 f.read((char*)v.data(),v.size()*sizeof(T));
 assert(f.good());
 return v;
}
template<class T> void save(string path,vector<T>& v){
 ofstream f(path,ios::binary);
 f.write((char*)v.data(),v.size()*sizeof(T));
 assert(f.good());
}
int main(int argc,char** argv){
 string folder=argv[1], chr=argv[2], prefix=folder+"/"+chr;
 ifstream samples(folder+"/train");
 vector<int> ids,groups;
 int id,g,totals[4]={};
 while(samples>>id>>g){
  ids.push_back(id); groups.push_back(g); totals[g]++;
 }
 int n=ids.size();
 assert(n>=18);
 vector<int> pos;
 vector<vector<unsigned>> counts;
 for(int i:ids){
  string base="raw/"+to_string(i)+"/"+chr;
  auto x=load<int>(base+".pos");
  auto y=load<unsigned>(base+".pair");
  assert(x.size()==y.size());
  if(pos.empty()) pos=x;
  if(pos!=x){
   vector<int> both;
   set_union(pos.begin(),pos.end(),x.begin(),x.end(),back_inserter(both));
   auto align=[&](auto& a,auto& b){
    vector<unsigned> z(both.size());
    size_t j=0;
    for(size_t k=0;k<both.size();k++) if(j<a.size() && a[j]==both[k]) z[k]=b[j++];
    assert(j==a.size()); b.swap(z);
   };
   if(pos!=both) for(auto& v:counts) align(pos,v);
   align(x,y); pos.swap(both);
  }
  counts.push_back(move(y));
 }
 vector<int> selected;
 vector<uint16_t> N,Y;
 N.reserve(n*pos.size()); Y.reserve(n*pos.size());
 for(size_t j=0;j<pos.size();j++){
  int covered[4]={};
  for(int i=0;i<n;i++) covered[groups[i]]+=counts[i][j]>=65536;
  bool keep=true;
  for(int k=0;k<4;k++) if(4*covered[k]<3*totals[k]) keep=false;
  if(!keep) continue;
  selected.push_back(pos[j]);
  for(auto& v:counts){N.push_back(v[j]>>16);Y.push_back(v[j]&65535);}
 }
 save(prefix+".pos",selected);save(prefix+".N",N);save(prefix+".Y",Y);
}
