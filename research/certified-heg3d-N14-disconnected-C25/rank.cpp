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
 int C=argc>1?atoi(argv[1]):16;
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


 int dim=dets.size();vector<double> coeff(dim);
 FILE* cf=fopen(argv[3],"r");assert(cf);for(auto &c:coeff)assert(fscanf(cf,"%lf",&c)==1);fclose(cf);
 unordered_set<D,Hash> base(dets.begin(),dets.end());
 vector<int> order(dim);for(int j=0;j<dim;++j)order[j]=j;
 sort(order.begin(),order.end(),[&](int a,int b){return abs(coeff[a])>abs(coeff[b]);});
 vector<int> doubles;for(int i:order)if(i>0&&i<dim-3000)doubles.push_back(i);
 int t0=12;
 auto kin=[&](D const& d){int t=0;for(int w=0;w<W;++w){auto a=d.w[w];while(a){int i=__builtin_ctzll(a)+64*w;t+=kn[i];a&=a-1;}}return t;};
 unordered_map<D,double,Hash> residual;residual.reserve(1200000);
 int np=atoi(argv[4]);int nr=atoi(argv[5]),nd=atoi(argv[6]);
 for(int p=0;p<np;++p){
  int col=order[p];const D &det=dets[col];vector<int> occ;
  for(int i=0;i<O;++i)if(det.has(i))occ.push_back(i);
  for(int ii=0;ii<14;++ii)for(int jj=ii+1;jj<14;++jj){
   int i=occ[ii],j=occ[jj];D tmp=det; int s1=tmp.parity(i);tmp.toggle(i);int s2=tmp.parity(j);tmp.toggle(j);
   for(auto ab:groups[gindex[i*O+j]]){
    int a=ab.a,b=ab.b;if(tmp.has(a)||tmp.has(b))continue;
    int d=same(a,i)&&same(b,j)?diff(a,i):0,e=same(a,j)&&same(b,i)?diff(a,j):0;if(d==e)continue;
    D dd=tmp;dd.toggle(a);dd.toggle(b);if(base.count(dd))continue;
    int s3=tmp.parity(b);D mid=tmp;mid.toggle(b);int s4=mid.parity(a);
    residual[dd]+=coeff[col]*s1*s2*s3*s4*((d?1./d:0.)-(e?1./e:0.));
   }
  }
  if(p%50==0)cerr<<"parent "<<p<<" candidates "<<residual.size()<<"\n";
 }
 using Sc=pair<double,D>;
 vector<Sc> scores;scores.reserve(residual.size());for(auto &x:residual)scores.push_back({x.second*x.second/max(1,kin(x.first)-t0),x.first});
 sort(scores.begin(),scores.end(),[](const Sc&a,const Sc&b){if(a.first!=b.first)return a.first>b.first;return a.second<b.second;});
 unordered_set<D,Hash> selected;
 for(int i=0;i<nr&&i<(int)scores.size();++i)selected.insert(scores[i].second);
 cerr<<"residual top "<<selected.size()<<" all "<<scores.size()<<"\n";
 residual.clear();residual.rehash(0);scores.clear();scores.shrink_to_fit();
 // Disconnected T2^2 candidates: disjoint hole/particle sets; rank abs products as
 // heuristic only, ignoring their possible cancellation and exact coefficient signs.
 int nparents=min(1600,(int)doubles.size());vector<D> excit;
 for(int i=0;i<nparents;++i){D d=dets[doubles[i]];for(int w=0;w<W;++w)d.w[w]^=ref.w[w];excit.push_back(d);}
 unordered_map<D,double,Hash> prod;prod.reserve(600000);
 for(int i=0;i<nparents;++i)for(int j=i+1;j<nparents;++j){
  D d=ref;bool okay=true;
  for(int w=0;w<W;++w){if(excit[i].w[w]&excit[j].w[w]){okay=false;break;}d.w[w]^=excit[i].w[w]^excit[j].w[w];}
  if(!okay||base.count(d)||selected.count(d))continue;
  double amp=abs(coeff[doubles[i]]*coeff[doubles[j]]/coeff[0]);prod[d]=max(prod[d],amp);
 }
 for(auto&x:prod)scores.push_back({x.second*x.second*max(1,kin(x.first)-t0),x.first});
 sort(scores.begin(),scores.end(),[](const Sc&a,const Sc&b){if(a.first!=b.first)return a.first>b.first;return a.second<b.second;});
 for(int i=0;i<nd&&i<(int)scores.size();++i)selected.insert(scores[i].second);
 cerr<<"product candidates "<<prod.size()<<", selected total "<<selected.size()<<"\n";
 vector<D> extra(dets.end()-3000,dets.end());extra.insert(extra.end(),selected.begin(),selected.end());sort(extra.begin(),extra.end());
 for(auto &d:extra){int n=0;for(int i=0;i<O;++i)if(d.has(i)){cout<<i<<" ";n++;}assert(n==14);cout<<"\n";}
}
