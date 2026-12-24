// Sparse continuum CID builder for periodic N=14 spin 7+7.
// Numerical trial-generation only; independent certificate reconstructs in Python.
#include <array>

#include <vector>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <cassert>
#include <string>
using namespace std;
using cpp_int=__int128_t;
static void add_checked(cpp_int& a,cpp_int b){cpp_int out;bool ov=__builtin_add_overflow(a,b,&out);assert(!ov);a=out;}
static string dec(cpp_int x){if(x==0)return "0";bool neg=x<0;__uint128_t a=neg?__uint128_t(-(x+1))+1:__uint128_t(x);string s;while(a){s.push_back(char(48+a%10));a/=10;}if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
constexpr int W=20;
struct D {
 array<uint64_t,W> w{};
 bool operator==(const D& x) const {return w==x.w;}
 bool operator<(const D& x) const {for(int j=W-1;j>=0;--j){if(w[j]!=x.w[j])return w[j]<x.w[j];}return false;}
 bool has(int i) const{return (w[i/64]>>(i%64))&1;}
 void toggle(int i){w[i/64]^=1ULL<<(i%64);}
 int parity(int i) const {
  int r=0;
  for(int j=0;j<i/64;++j) r^=__builtin_parityll(w[j]);
  r^=__builtin_parityll(w[i/64]&((1ULL<<(i%64))-1));
  return r?-1:1;
 }
};
struct Hash {size_t operator()(const D& d) const {
 uint64_t h=0x9e3779b97f4a7c15ULL;
 for(auto x:d.w) h=(h^(x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2)));
 return h;
}};
struct P {int x,y,z;int norm()const{return x*x+y*y+z*z;}};
struct Pair {int a,b;};
struct Row {int32_t row,col;double value;};

int main(int argc,char**argv){
 assert(argc==4); int C=atoi(argv[1]);
 int m=(int)sqrt(C);
 vector<P> k;
 for(int x=-m;x<=m;++x)for(int y=-m;y<=m;++y)for(int z=-m;z<=m;++z)
   if(x*x+y*y+z*z<=C)k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](P a,P b){return make_tuple(a.norm(),a.x,a.y,a.z)<make_tuple(b.norm(),b.x,b.y,b.z);});
 int K=k.size(),O=2*K;assert(O<=64*W);assert(K>=7);
 vector<int> kn(O);for(int i=0;i<O;i++)kn[i]=k[i%K].norm();
 vector<int> d2(K*K);for(int i=0;i<K;i++)for(int j=0;j<K;j++){P a=k[i],b=k[j];d2[i*K+j]=(a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y)+(a.z-b.z)*(a.z-b.z);}
 auto diff=[&](int i,int j){return d2[(i%K)*K+(j%K)];};
 auto same=[&](int i,int j){return i/K==j/K;};
 map<tuple<int,int,int,int>,int> grp_id;
 vector<vector<Pair>> groups;
 vector<int> gindex(O*O,-1);
 for(int i=0;i<O;i++)for(int j=i+1;j<O;j++){
  auto a=k[i%K], b=k[j%K];
  auto gkey=make_tuple(i/K+j/K,a.x+b.x,a.y+b.y,a.z+b.z);
  auto it=grp_id.find(gkey);
  int g;
  if(it==grp_id.end()){g=groups.size();grp_id.emplace(gkey,g);groups.emplace_back();}else g=it->second;
  groups[g].push_back({i,j});gindex[i*O+j]=g;
 }
 D ref;vector<int> ro;
 for(int s=0;s<2;s++)for(int i=0;i<7;i++){ro.push_back(s*K+i);ref.toggle(s*K+i);}
 unordered_set<D,Hash> ds;ds.insert(ref);
 for(int ii=0;ii<14;ii++)for(int jj=ii+1;jj<14;jj++){
  int i=ro[ii],j=ro[jj];
  for(auto ab:groups[gindex[i*O+j]]){
   if(ref.has(ab.a)||ref.has(ab.b))continue;
   D d=ref;d.toggle(i);d.toggle(j);d.toggle(ab.a);d.toggle(ab.b);ds.insert(d);
  }
 }
 vector<D> dets;
 for(auto d:ds)if(!(d==ref))dets.push_back(d);
 sort(dets.begin(),dets.end());dets.insert(dets.begin(),ref);
 if(argc>2){
  FILE* ex=fopen(argv[2],"r");assert(ex);
  vector<D> exs;
  while(true){
   int i;if(fscanf(ex,"%d",&i)!=1)break;
   assert(i>=0&&i<O);D d;d.toggle(i);
   for(int j=1;j<14;j++){assert(fscanf(ex,"%d",&i)==1);assert(i>=0&&i<O&&!d.has(i));d.toggle(i);}
   assert(ds.find(d)==ds.end());exs.push_back(d);
  }
  fclose(ex);sort(exs.begin(),exs.end());assert(adjacent_find(exs.begin(),exs.end())==exs.end());
  cerr<<"Extra "<<exs.size()<<"\n";dets.insert(dets.end(),exs.begin(),exs.end());
 }

 int dim=dets.size();
 unordered_map<D,int,Hash> ix;ix.reserve(2*dim);
 for(int i=0;i<dim;i++)ix.emplace(dets[i],i);
 cerr<<"C "<<C<<" spatial "<<K<<" spin "<<O<<" DIM "<<dim<<"\n";
 FILE* cf=fopen(argv[3],"r");assert(cf);
 vector<long long> c(dim);
 for(int i=0;i<dim;i++)assert(fscanf(cf,"%lld",&c[i])==1);
 long long dummy;assert(fscanf(cf,"%lld",&dummy)!=1);fclose(cf);
 for(int j=0;j<dim;j++){cout<<c[j];for(int i=0;i<O;i++)if(dets[j].has(i))cout<<" "<<i;cout<<"\n";} }
