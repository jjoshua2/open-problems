#include <vector>
#include <array>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <cstdint>
#include <cassert>
#include <random>
#include <omp.h>
using namespace std;
struct Hop{int j,sign;};
struct UH{int r,g,sign;};
static int nspin,ndim,nrep;
static vector<int> basis,rep,rep_idx,canon_g,orb,idx;
static vector<vector<Hop>> hops;
static vector<vector<UH>> uh;
static array<vector<int>,16> trans,sgn;
static vector<vector<int>> stab;
static vector<uint8_t> dob;
static vector<double> ratio;
int pc(int x){return __builtin_popcount((unsigned)x);}
pair<int,int> translate(int b,int dx,int dy){
  int bt=0, sign=1;
  for(int k=0;k<16;k++)if(b>>k&1){
    int x=k/4,y=k%4, z=((x+dx)%4)*4+(y+dy)%4;
    if(y+dy>=4)sign=-sign;
    if(pc(bt>>(z+1))%2)sign=-sign;
    bt|=1<<z;
  }
  return {bt,sign};
}
extern "C" int init(int n){
 nspin=n; basis.clear();rep.clear();idx.assign(1<<16,-1);
 for(int b=0;b<(1<<16);b++)if(pc(b)==n){idx[b]=basis.size();basis.push_back(b);}
 ndim=basis.size();
 for(int g=0;g<16;g++){
    trans[g].resize(ndim);sgn[g].resize(ndim);
    for(int i=0;i<ndim;i++){
      auto [bt,s]=translate(basis[i],g/4,g%4);
      assert(idx[bt]>=0); trans[g][i]=idx[bt];sgn[g][i]=s;
    }
 }
 canon_g.assign(ndim,-1);rep_idx.assign(ndim,-1);orb.assign(ndim,0);
 for(int i=0;i<ndim;i++){
    if(rep_idx[i]!=-1)continue;
    int id=rep.size();rep.push_back(i);
    for(int g=0;g<16;g++){int j=trans[g][i];rep_idx[j]=id;}
 }
 nrep=rep.size();stab.assign(nrep,{});
 for(int i=0;i<ndim;i++){
    int r=rep_idx[i], j=rep[r];
    for(int g=0;g<16;g++)if(trans[g][i]==j){canon_g[i]=g;break;}
    assert(canon_g[i]>=0);orb[r]++;
 }
 hops.assign(ndim,{});
 for(int i=0;i<ndim;i++){
    int b=basis[i];
    for(int p=0;p<16;p++)for(int d=0;d<4;d++){
       int px=p/4,py=p%4;
       int qx=(px+(d==0?1:d==1?-1:0)+4)%4,qy=(py+(d==2?1:d==3?-1:0)+4)%4;
       int q=4*qx+qy;
       if(!(b>>p&1) || (b>>q&1))continue;
       int lo=min(p,q), hi=max(p,q);
       int sign=(pc(b&((1<<hi)-(1<<(lo+1))))%2?1:-1);
       if(abs(qy-py)==3)sign=-sign;
       hops[i].push_back({idx[b^(1<<p)^(1<<q)],sign});
    }
 }
 uh.assign(nrep,{});
 for(int r=0;r<nrep;r++){
   int i=rep[r];
   for(auto h:hops[i]){
      int gc=canon_g[h.j],j=rep_idx[h.j];
      uh[r].push_back({j,gc,h.sign*sgn[gc][h.j]});
   }
   for(int g=0;g<16;g++)if(trans[g][i]==i)stab[r].push_back(g);
 }
 dob.resize(size_t(nrep)*ndim);ratio.resize(nrep*nrep);
 for(int r=0;r<nrep;r++){
   for(int d=0;d<ndim;d++)dob[size_t(r)*ndim+d]=pc(basis[rep[r]]&basis[d]);
   for(int j=0;j<nrep;j++)ratio[r*nrep+j]=sqrt(double(orb[r])/orb[j]);
 }
 cerr<<"one-spin basis "<<ndim<<", representatives "<<nrep<<", vector "<<nrep*ndim<<endl;
 return nrep*ndim;
}
extern "C" void project(const double* in,double* out){
 #pragma omp parallel for schedule(static)
 for(int r=0;r<nrep;r++){
    int i=rep[r]; auto* src=in+size_t(r)*ndim;auto* dst=out+size_t(r)*ndim;
    for(int d=0;d<ndim;d++){
       double sum=0;
       for(auto g:stab[r])sum+=sgn[g][i]*sgn[g][d]*src[trans[g][d]];
       dst[d]=sum/stab[r].size();
    }
 }
}
extern "C" void apply(const double* in,double* out,double U){
 #pragma omp parallel for schedule(static)
 for(int r=0;r<nrep;r++){
   auto* row=in+size_t(r)*ndim;auto* dest=out+size_t(r)*ndim;auto* b=dob.data()+size_t(r)*ndim;
   for(int d=0;d<ndim;d++){
       double s=U*b[d]*row[d];
       for(auto h:hops[d])s+=h.sign*row[h.j];
       dest[d]=s;
   }
   for(auto h:uh[r]){
       auto* src=in+size_t(h.r)*ndim;
       auto& tr=trans[h.g];auto& s=sgn[h.g]; double w=h.sign*ratio[r*nrep+h.r];
       for(int d=0;d<ndim;d++)dest[d]+=w*s[d]*src[tr[d]];
   }
 }
}
