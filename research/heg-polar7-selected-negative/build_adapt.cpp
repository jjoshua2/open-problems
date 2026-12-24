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
 int K=k.size(),O=K;assert(O<=64*W);assert(K>=7);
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
 for(int s=0;s<1;s++)for(int i=0;i<7;i++){ro.push_back(s*K+i);ref.toggle(s*K+i);}
 unordered_set<D,Hash> ds;ds.insert(ref);
 for(int ii=0;ii<7;ii++)for(int jj=ii+1;jj<7;jj++){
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
   for(int j=1;j<7;j++){assert(fscanf(ex,"%d",&i)==1);assert(i>=0&&i<O&&!d.has(i));d.toggle(i);}
   assert(ds.find(d)==ds.end());exs.push_back(d);
  }
  fclose(ex);sort(exs.begin(),exs.end());assert(adjacent_find(exs.begin(),exs.end())==exs.end());
  cerr<<"Extra "<<exs.size()<<"\n";dets.insert(dets.end(),exs.begin(),exs.end());
 }


 // Two-density connected-residual ranking using largest parent amplitudes.
 const int base=dets.size(), PARENTS=400, KEEP=5000;assert(base==23290);
 unordered_set<D,Hash> existing(dets.begin(),dets.end());
 vector<double> ca(base),cb(base);
 for(int r=0;r<2;r++){
  FILE* af=fopen(r==0?"parent_adapt_rs1.txt":"parent_adapt_rs2.txt","r");assert(af);
  auto& c=r==0?ca:cb; for(int i=0;i<base;i++)assert(fscanf(af,"%lf",&c[i])==1);fclose(af);
 }
 vector<int> ps,p0,p1;for(int i=0;i<base;i++)(i<8290?p0:p1).push_back(i);
 auto parent_cmp=[&](int a,int b){double x=max(abs(ca[a]),abs(cb[a])),y=max(abs(ca[b]),abs(cb[b]));return x>y||(x==y&&a<b);};
 sort(p0.begin(),p0.end(),parent_cmp);sort(p1.begin(),p1.end(),parent_cmp);
 ps.insert(ps.end(),p0.begin(),p0.begin()+200);ps.insert(ps.end(),p1.begin(),p1.begin()+200);
 unordered_map<D,array<double,2>,Hash> candidates;
 for(int jj=0;jj<PARENTS;jj++){
  int col=ps[jj];D det=dets[col];vector<int> occ;for(int i=0;i<O;i++)if(det.has(i))occ.push_back(i);
  for(int ii=0;ii<7;ii++)for(int j=ii+1;j<7;j++){
   int i=occ[ii],k0=occ[j];D tmp=det;int s1=tmp.parity(i);tmp.toggle(i);int s2=tmp.parity(k0);tmp.toggle(k0);
   for(auto ab:groups[gindex[i*O+k0]]){
    int a=ab.a,b=ab.b;if(tmp.has(a)||tmp.has(b))continue;
    int d=diff(a,i),e=diff(a,k0);if(d==e)continue;
    D dd=tmp;dd.toggle(a);dd.toggle(b);if(existing.count(dd))continue;
    int s3=tmp.parity(b);D mid=tmp;mid.toggle(b);int s4=mid.parity(a);
    double v=s1*s2*s3*s4*((d?1./d:0.)-(e?1./e:0.));
    auto& ar=candidates[dd];ar[0]+=v*ca[col];ar[1]+=v*cb[col];
   }
  }
 }
 int tref=0;for(int i:ro)tref+=kn[i];
 vector<pair<double,D>> rank;
 for(auto& x:candidates){
  int t=0;for(int i=0;i<O;i++)if(x.first.has(i))t+=kn[i];
  double score=max(x.second[0]*x.second[0],x.second[1]*x.second[1])/max(1,t-tref);
  rank.push_back({score,x.first});
 }
 auto order=[](const auto& a,const auto& b){return a.first>b.first||(a.first==b.first&&a.second<b.second);};
 int mkeep=min((int)rank.size(),KEEP);if(mkeep<(int)rank.size())nth_element(rank.begin(),rank.begin()+mkeep,rank.end(),order);
 vector<D> extra;for(int i=0;i<mkeep;i++)extra.push_back(rank[i].second);
 sort(extra.begin(),extra.end());
 cerr<<"ranked "<<rank.size()<<" extra "<<extra.size()<<"\n";
 FILE* ex=fopen("extras_adapt5000.txt","w");assert(ex);
 for(auto d:extra){bool first=true;for(int i=0;i<O;i++)if(d.has(i)){if(!first)fputc(' ',ex);fprintf(ex,"%d",i);first=false;}fputc('\n',ex);}fclose(ex);
 dets.insert(dets.end(),extra.begin(),extra.end());
 candidates.clear();rank.clear();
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
  assert(occ.size()==7);
  int32_t t=0;for(auto i:occ)t+=kn[i];assert(fwrite(&t,sizeof(t),1,tf)==1);
  double diag=0.;
  for(int ii=0;ii<7;ii++)for(int jj=ii+1;jj<7;jj++){
   int i=occ[ii],j=occ[jj];
   if(same(i,j))diag-=1./diff(i,j);
  }
  emit(col,col,diag);
  for(int ii=0;ii<7;ii++)for(int jj=ii+1;jj<7;jj++){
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
  if(col&&col%4000==0)cerr<<"col "<<col<<" nnz "<<nnz<<"\n";
 }
 fclose(f);fclose(tf);
 cerr<<"entries "<<nnz<<"\n";
}
