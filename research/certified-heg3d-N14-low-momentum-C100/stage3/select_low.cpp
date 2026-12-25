#include <array>
#include <vector>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <cassert>
#include <cstdint>
using namespace std;using D=array<uint16_t,14>;using P=array<int,3>;
struct Hash{size_t operator()(D const&d)const{size_t h=0;for(int x:d)h=(h*1000003)^x;return h;}};
int norm(P p){return p[0]*p[0]+p[1]*p[1]+p[2]*p[2];}
struct Double{vector<uint16_t> h,a;long double c;};
int main(int argc,char**argv){
 assert(argc==6);int C=100,m=10,cut=atoi(argv[1]),parents=atoi(argv[2]),np=atoi(argv[3]),nr=atoi(argv[4]),dparents=atoi(argv[5]);
 vector<P> k;for(int x=-m;x<=m;x++)for(int y=-m;y<=m;y++)for(int z=-m;z<=m;z++)if(norm({x,y,z})<=C)k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](P a,P b){return make_pair(norm(a),a)<make_pair(norm(b),b);});int K=k.size();assert(K==4169);
 auto diff=[&](int i,int j){auto a=k[i%K],b=k[j%K];return norm({a[0]-b[0],a[1]-b[1],a[2]-b[2]});};auto same=[&](int i,int j){return i/K==j/K;};
 vector<D> dets;vector<int64_t> c;unordered_set<D,Hash> base;
 ifstream f("parent.txt");int64_t c0,c1;while(f>>c0){assert(f>>c1&&c1==0);D d;for(auto&x:d){int i;assert(f>>i);x=i;}assert(base.insert(d).second);dets.push_back(d);c.push_back(c0);}
 assert(dets.size()==451973);D ref=dets[0];vector<int> order;
 for(int i=0;i<(int)dets.size();i++){bool low=true;for(int x:dets[i])if(norm(k[x%K])>25){low=false;break;}if(low)order.push_back(i);}
 sort(order.begin(),order.end(),[&](int a,int b){return abs(c[a])>abs(c[b]);});assert(order[0]==0);
 auto exc=[&](const D&d){int n=0;for(int x:d)n+=(x%K>=7);return n;};
 auto kin=[&](const D&d){int n=0;for(int x:d)n+=norm(k[x%K]);return n;};
 // Explicit canonical simultaneous pair operator: remove h in increasing order,
 // create a in decreasing order. Fermion sign from occupied-order parity.
 auto apply=[&](const D&d,const vector<uint16_t>&h,const vector<uint16_t>&a){
  vector<uint16_t> v(d.begin(),d.end());int s=1;
  for(int x:h){auto j=lower_bound(v.begin(),v.end(),x);assert(j!=v.end()&&*j==x);if((j-v.begin())&1)s=-s;v.erase(j);}
  for(int t=(int)a.size()-1;t>=0;t--){int x=a[t];auto j=lower_bound(v.begin(),v.end(),x);assert(j==v.end()||*j!=x);if((j-v.begin())&1)s=-s;v.insert(j,x);}
  D out;copy(v.begin(),v.end(),out.begin());return make_pair(out,s);
 };
 vector<Double> ds,high;
 for(int i:order){int ex=exc(dets[i]);if(ex<2||ex>4)continue;
  if(ex==2&&ds.size()>=(size_t)dparents)continue;
  if(ex>=3&&high.size()>=2500)continue;
  Double a;for(int x:ref)if(!binary_search(dets[i].begin(),dets[i].end(),x))a.h.push_back(x);
  for(int x:dets[i])if(!binary_search(ref.begin(),ref.end(),x))a.a.push_back(x);
  assert(a.h.size()==(size_t)ex&&a.a.size()==(size_t)ex);auto x=apply(ref,a.h,a.a);assert(x.first==dets[i]);a.c=(long double)c[i]*x.second/c[0];
  if(ex==2)ds.push_back(a);else high.push_back(a);
  if(ds.size()>=(size_t)dparents&&high.size()>=2500)break;
 }
 unordered_map<D,long double,Hash> prod;prod.reserve(1000000);
 auto overlap=[](const vector<uint16_t>&a,const vector<uint16_t>&b){for(int x:a)for(int y:b)if(x==y)return true;return false;};
 for(int i=0;i<(int)high.size();i++){auto a=apply(ref,high[i].h,high[i].a);for(int j=0;j<(int)ds.size();j++){
   if(overlap(high[i].h,ds[j].h)||overlap(high[i].a,ds[j].a))continue;
   auto b=apply(a.first,ds[j].h,ds[j].a);if(base.count(b.first))continue;
   // Coherent high-rank disconnected proxy. T2*T3 and T2*T2^2/2;
   // divide rank6 by three for its three pair-partition multiplicity in pure T2^3/6.
   prod[b.first]+=c[0]*high[i].c*ds[j].c*a.second*b.second/(high[i].h.size()==4?3.L:1.L);
 }}
 using Sc=pair<long double,D>;vector<Sc> score;score.reserve(prod.size());
 for(auto &x:prod)score.push_back({x.second*x.second*(kin(x.first)-12),x.first});
 auto cmp=[](const Sc&a,const Sc&b){return a.first==b.first?a.second<b.second:a.first>b.first;};sort(score.begin(),score.end(),cmp);
 unordered_map<D,long double,Hash> select;for(int i=0;i<np&&i<(int)score.size();i++)select.emplace(score[i].second,prod.at(score[i].second));
 cerr<<"products parents "<<ds.size()<<" higher-parent "<<high.size()<<" candidates "<<prod.size()<<" selected "<<select.size()<<"\n";
 prod.clear();prod.rehash(0);score.clear();score.shrink_to_fit();
 // Momentum conservation pair groups restricted to moderate virtual cutoff; a separate
 // total kinetic excess cap avoids exploding weak states. All candidate states still
 // retain exactly the C100 Hamiltonian when selected.
 using G=array<int,4>;map<G,vector<pair<int,int>>> groups;
 vector<int> low;for(int i=0;i<2*K;i++)if(norm(k[i%K])<=cut)low.push_back(i);
 auto key=[&](int a,int b){P x=k[a%K],y=k[b%K];return G{a/K+b/K,x[0]+y[0],x[1]+y[1],x[2]+y[2]};};
 for(int i=0;i<(int)low.size();i++)for(int j=i+1;j<(int)low.size();j++)groups[key(low[i],low[j])].push_back({low[i],low[j]});
 unordered_map<D,long double,Hash> residual;residual.reserve(1000000);
 vector<int> hops;for(int i:order)if(exc(dets[i])>=3&&exc(dets[i])<=4)hops.push_back(i);
 for(int pp=0;pp<min((int)hops.size(),parents);pp++){
  int col=hops[pp];D d=dets[col];int kt=kin(d);
  for(int ii=0;ii<14;ii++)for(int jj=ii+1;jj<14;jj++){
   int i=d[ii],j=d[jj];auto g=groups.find(key(i,j));if(g==groups.end())continue;
   array<uint16_t,12> common;int n=0;for(int i=0;i<14;i++)if(i!=ii&&i!=jj)common[n++]=d[i];
   for(auto ab:g->second){
    int a=ab.first,b=ab.second;
    if(binary_search(common.begin(),common.end(),a)||binary_search(common.begin(),common.end(),b))continue;
    int t=kt+norm(k[a%K])+norm(k[b%K])-norm(k[i%K])-norm(k[j%K]);if(t>48)continue;
    int da=same(a,i)&&same(b,j)?diff(a,i):0,db=same(a,j)&&same(b,i)?diff(a,j):0;if(da==db)continue;
    D dd;copy(common.begin(),common.end(),dd.begin());dd[12]=a;dd[13]=b;sort(dd.begin(),dd.end());if(exc(dd)<5||base.count(dd)||select.count(dd))continue;
    int ia=lower_bound(dd.begin(),dd.end(),a)-dd.begin(),ib=lower_bound(dd.begin(),dd.end(),b)-dd.begin();int s=((ii+jj+ia+ib)&1)?-1:1;
    long double v=(da?1.L/da:0)-(db?1.L/db:0);residual[dd]+=s*v*c[col];
   }
  }
  if(pp%200==0)cerr<<"resid parent "<<pp<<" candidates "<<residual.size()<<"\n";
 }
 score.reserve(nr);for(auto &x:residual){Sc a={x.second*x.second/max(1,kin(x.first)-12),x.first};
 if(score.size()<(size_t)nr){score.push_back(a);push_heap(score.begin(),score.end(),cmp);}
 else if(cmp(a,score.front())){pop_heap(score.begin(),score.end(),cmp);score.back()=a;push_heap(score.begin(),score.end(),cmp);}}
 sort(score.begin(),score.end(),cmp);
 int added=0;for(int i=0;i<nr&&i<(int)score.size();i++){auto d=score[i].second;select.emplace(d,-.05L*residual.at(d)/max(1,kin(d)-12));added++;}
 cerr<<"residual selected "<<added<<" all "<<residual.size()<<" combined "<<select.size()<<"\n";
 for(int i=0;i<(int)dets.size();i++){cout<<c[i]<<" 0";for(int x:dets[i])cout<<" "<<x;cout<<"\n";}
 map<int,int> ranks;
 vector<D> out;for(auto &x:select)out.push_back(x.first);sort(out.begin(),out.end());
 for(auto &d:out){auto x=llround(select.at(d));ranks[exc(d)]++;cout<<x<<" 0";for(int j:d)cout<<" "<<j;cout<<"\n";}
 for(auto x:ranks)cerr<<"rank "<<x.first<<" selected "<<x.second<<"\n";
}
