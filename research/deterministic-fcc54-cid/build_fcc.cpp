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
static_assert(sizeof(Row)==16);
int main(int argc,char**argv){
 int C=argc>1?atoi(argv[1]):24; int keep=argc>2?atoi(argv[2]):2500; const int N=54,n=27;
 int m=(int)sqrt(C);
 vector<P> k;
 for(int x=-m;x<=m;++x)for(int y=-m;y<=m;++y)for(int z=-m;z<=m;++z)
   if(x*x+y*y+z*z<=C && ((x-y)%2==0) && ((x-z)%2==0))k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](P a,P b){return make_tuple(a.norm(),a.x,a.y,a.z)<make_tuple(b.norm(),b.x,b.y,b.z);});
 int K=k.size(),O=2*K;assert(O<=64*W);assert(K>=n);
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
 for(int s=0;s<2;s++)for(int i=0;i<n;i++){ro.push_back(s*K+i);ref.toggle(s*K+i);}
 vector<pair<double,D>> ranked;
 for(int ii=0;ii<N;ii++)for(int jj=ii+1;jj<N;jj++){
  int i=ro[ii],j=ro[jj];
  for(auto ab:groups[gindex[i*O+j]]){
   if(ref.has(ab.a)||ref.has(ab.b))continue;
   int a=ab.a,b=ab.b;
   int direct=(same(a,i)&&same(b,j))?diff(a,i):0;
   int exc=(same(a,j)&&same(b,i))?diff(a,j):0;
   double v=(direct?1./direct:0.)-(exc?1./exc:0.);
   if(v==0.)continue;
   int dt=kn[a]+kn[b]-kn[i]-kn[j];assert(dt>0);
   double score=v*v/dt;
   D d=ref;d.toggle(i);d.toggle(j);d.toggle(a);d.toggle(b);ranked.emplace_back(score,d);
  }
 }
 cerr<<"connected candidates "<<ranked.size()<<"\n";
 sort(ranked.begin(),ranked.end(),[](const auto&a,const auto&b){return a.first>b.first || (a.first==b.first&&a.second<b.second);});
 vector<D> dets; for(int i=0;i<min(keep,(int)ranked.size());i++)dets.push_back(ranked[i].second);
 sort(dets.begin(),dets.end());assert(adjacent_find(dets.begin(),dets.end())==dets.end());dets.insert(dets.begin(),ref);
 FILE* occf=fopen("det_basis.txt","w");assert(occf);
 for(auto d:dets){bool first=true;for(int i=0;i<O;i++)if(d.has(i)){if(!first)fputc(' ',occf);fprintf(occf,"%d",i);first=false;}fputc('\n',occf);}fclose(occf);
 int dim=dets.size();
 unordered_map<D,int,Hash> ix;ix.reserve(2*dim);
 for(int i=0;i<dim;i++)ix.emplace(dets[i],i);
 cerr<<"C "<<C<<" spatial "<<K<<" spin "<<O<<" DIM "<<dim<<"\n";
 FILE* f=fopen(("entries_C"+to_string(C)+".bin").c_str(),"wb");
 FILE* tf=fopen(("kinetic_C"+to_string(C)+".bin").c_str(),"wb");assert(f&&tf);
 long long nnz=0;
 auto emit=[&](int r,int c,double v){Row a{(int32_t)r,(int32_t)c,v};assert(fwrite(&a,sizeof(a),1,f)==1);nnz++;};
 for(int col=0;col<dim;col++){
  const D& det=dets[col];vector<int> occ;
  for(int i=0;i<O;i++)if(det.has(i))occ.push_back(i);
  assert(occ.size()==N);
  int32_t t=0;for(auto i:occ)t+=kn[i];assert(fwrite(&t,sizeof(t),1,tf)==1);
  double diag=0.;
  for(int ii=0;ii<N;ii++)for(int jj=ii+1;jj<N;jj++){
   int i=occ[ii],j=occ[jj];
   if(same(i,j))diag-=1./diff(i,j);
  }
  emit(col,col,diag);
  for(int ii=0;ii<N;ii++)for(int jj=ii+1;jj<N;jj++){
   int i=occ[ii],j=occ[jj];
   D tmp=det;int s1=tmp.parity(i);tmp.toggle(i);int s2=tmp.parity(j);tmp.toggle(j);
   for(auto ab:groups[gindex[i*O+j]]){
    int a=ab.a,b=ab.b;
    if(tmp.has(a)||tmp.has(b))continue;
    int d=same(a,i)&&same(b,j)?diff(a,i):0;
    int e=same(a,j)&&same(b,i)?diff(a,j):0;
    if(d==e)continue;
    D dd=tmp;dd.toggle(a);dd.toggle(b);
    auto at=ix.find(dd);if(at==ix.end()||at->second<=col)continue;
    int row=at->second;
    int s3=tmp.parity(b);D mid=tmp;mid.toggle(b);int s4=mid.parity(a);
    double v=s1*s2*s3*s4*((d?1./d:0.)-(e?1./e:0.));
    emit(row,col,v);emit(col,row,v);
   }
  }
  if(col&&col%1000==0)cerr<<"col "<<col<<" nnz "<<nnz<<"\n";
 }
 fclose(f);fclose(tf);
 cerr<<"entries "<<nnz<<"\n";
}
