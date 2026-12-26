// Stochastic series expansion for two sign-problem-free models, ground-state energies.
//   ./sse ising  LX LY O|P h beta warm sweeps bins seed     H = -sum ZZ - h sum X       (Sandvik 2003 cluster update)
//   ./sse afm    LX LY O|P 0 beta warm sweeps bins seed     H = sum S.S, square lattice  (operator loops)
//   ./sse honey  LX LY P   0 beta warm sweeps bins seed     same on the honeycomb lattice, 2*LX*LY sites
// Prints one line per bin: energy per site by the plain estimator, a low-noise estimator, and two control variates with mean zero.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace std;
struct Rng{ uint64_t s[4]; static uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
  Rng(uint64_t z){ for(auto&v:s){ z+=0x9e3779b97f4a7c15ULL; uint64_t x=z; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; v=x^(x>>31);} }
  uint64_t next(){ uint64_t r=rot(s[0]+s[3],23)+s[0],t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rot(s[3],45); return r; }
  double u(){ return (next()>>11)*0x1.0p-53; } uint32_t below(uint32_t n){ return (uint32_t)(((next()>>32)*(uint64_t)n)>>32); } };
int N; vector<pair<int,int>> B; vector<vector<int>> nb;
void lattice(const char*m,int X,int Y,bool per){
  if(!strcmp(m,"honey")){ N=2*X*Y; auto id=[&](int x,int y,int s){return 2*(((y+Y)%Y)*X+(x+X)%X)+s;};
    for(int y=0;y<Y;y++)for(int x=0;x<X;x++){ B.push_back({id(x,y,0),id(x,y,1)}); B.push_back({id(x,y,0),id(x-1,y,1)}); B.push_back({id(x,y,0),id(x,y-1,1)}); } }
  else { N=X*Y; for(int y=0;y<Y;y++)for(int x=0;x<X;x++){ int i=y*X+x; if(x+1<X||per) B.push_back({i,y*X+(x+1)%X}); if(y+1<Y||per) B.push_back({i,((y+1)%Y)*X+x}); } }
  nb.resize(N); for(auto&b:B){ nb[b.first].push_back(b.second); nb[b.second].push_back(b.first); } }
vector<int> par; int root(int a){ while(par[a]!=a){ par[a]=par[par[a]]; a=par[a]; } return a; }
int main(int c,char**v){
  const char*model=v[1]; int X=atoi(v[2]),Y=atoi(v[3]); bool per=v[4][0]=='P'; double h=atof(v[5]),beta=atof(v[6]); long warm=atol(v[7]),sw=atol(v[8]); int bins=atoi(v[9]); Rng r(atoll(v[10]));
  lattice(model,X,Y,per); int Nb=B.size(); auto t0=chrono::steady_clock::now();
  vector<int8_t> s(N); vector<int> op(max(20L,(long)(N*4)),0); long n=0;
  if(!strcmp(model,"ising")){
    for(auto&x:s) x=1;                                                    // op: 0 none, 1..N constant, N+1..2N flip, 2N+1.. bond
    double W=N*h+2.0*Nb,ps=N*h/W; vector<int> lo,hi,cur(N),first(N); vector<char> fl;
    double a[4]={0,0,0,0}; long per_bin=sw/bins;
    for(long t=0;t<warm+sw;t++){
      long M=op.size(); double S=0; for(auto&b:B) S+=s[b.first]*s[b.second]; double Sbar=0; long nbond=0;
      for(long p=0;p<M;p++){ int o=op[p];
        if(o==0){ if(r.u()*(M-n)<beta*W){ if(r.u()<ps){ op[p]=1+r.below(N); n++; } else { int b=r.below(Nb); if(s[B[b].first]==s[B[b].second]){ op[p]=2*N+1+b; n++; } } } }
        else if(o<=N||o>2*N){ if(r.u()*beta*W<(M-n+1)){ op[p]=0; n--; } }
        else { int i=o-N-1; double q=0; for(int j:nb[i]) q+=s[j]; S-=2*s[i]*q; s[i]=-s[i]; }
        if(op[p]){ Sbar+=S; if(op[p]>2*N) nbond++; } }
      if(n) Sbar/=n;
      par.resize(N); for(int i=0;i<N;i++){ par[i]=i; cur[i]=i; first[i]=i; } lo.clear(); hi.clear();
      for(long p=0;p<M;p++){ int o=op[p]; if(!o) continue;
        if(o>2*N){ int a1=root(cur[B[o-2*N-1].first]),b1=root(cur[B[o-2*N-1].second]); if(a1!=b1) par[max(a1,b1)]=min(a1,b1); }
        else { int i=(o-1)%N; lo.push_back(cur[i]); int k=par.size(); par.push_back(k); cur[i]=k; hi.push_back(k); } }
      for(int i=0;i<N;i++) if(cur[i]!=first[i]){ int a1=root(cur[i]),b1=root(first[i]); if(a1!=b1) par[max(a1,b1)]=min(a1,b1); }
      fl.resize(par.size()); for(size_t k=0;k<par.size();k++) if(par[k]==(int)k) fl[k]=r.next()>>63;
      long nsame=0,ndiff=0,q=0;
      for(long p=0;p<M;p++){ int o=op[p]; if(!o||o>2*N) continue; int a1=root(lo[q]),b1=root(hi[q]); q++; if(a1==b1) nsame++; else { ndiff++; if(fl[a1]!=fl[b1]) op[p]=o<=N?o+N:o-N; } }
      for(int i=0;i<N;i++) if(fl[root(i)]) s[i]=-s[i];
      if(t<warm){ if(n*1.3>op.size()) op.resize((size_t)(n*1.4)+10,0); continue; }
      a[0]+=(-n/beta+h*N+Nb)/N; a[1]+=(-0.5*ndiff/beta-Sbar)/N; a[2]+=((nsame+0.5*ndiff)/beta-h*N)/N; a[3]+=(nbond/beta-Nb-Sbar)/N;
      if((t-warm+1)%per_bin==0){ for(double&x:a) printf("%.9f ",x/per_bin),x=0; printf("\n"); fflush(stdout); }
    }
  } else {
    for(int i=0;i<N;i++) s[i]=0; vector<int8_t> sub(N,0); sub[0]=1; vector<int> st{0}; while(st.size()){ int i=st.back(); st.pop_back(); for(int j:nb[i]) if(!sub[j]){ sub[j]=-sub[i]; st.push_back(j); } } for(int i=0;i<N;i++) s[i]=sub[i];
    vector<int> X4,fst(N),lst(N); double a[4]={0,0,0,0}; long per_bin=sw/bins;     // op: 0 none, 2*(b+1) diagonal, 2*(b+1)+1 off-diagonal
    for(long t=0;t<warm+sw;t++){
      long M=op.size(); double S=0; for(auto&b:B) S+=0.25*s[b.first]*s[b.second]; double Sbar=0; long nd=0;
      for(long p=0;p<M;p++){ int o=op[p];
        if(!o){ int b=r.below(Nb); if(s[B[b].first]!=s[B[b].second]&&r.u()*2*(M-n)<beta*Nb){ op[p]=2*(b+1); n++; } }
        else if(!(o&1)){ if(r.u()*beta*Nb<2*(M-n+1)){ op[p]=0; n--; } }
        else { int b=o/2-1,i=B[b].first,j=B[b].second; double q=0; for(int k:nb[i]) if(k!=j) q+=s[i]*s[k]; for(int k:nb[j]) if(k!=i) q+=s[j]*s[k]; S-=0.5*q; s[i]=-s[i]; s[j]=-s[j]; }
        if(op[p]){ Sbar+=S; nd+=!(op[p]&1); } }
      if(n) Sbar/=n;
      if(t>=warm){ a[0]+=(-n/beta+0.25*Nb)/N; a[1]+=3*Sbar/N; a[2]+=(-(double)n/beta+0.25*Nb-3*Sbar)/N; a[3]+=(nd/beta-(0.25*Nb-Sbar))/N;
        if((t-warm+1)%per_bin==0){ for(double&x:a) printf("%.9f ",x/per_bin),x=0; printf("\n"); fflush(stdout); } }
      X4.assign(4*M,-1); fill(fst.begin(),fst.end(),-1); fill(lst.begin(),lst.end(),-1);
      for(long p=0;p<M;p++) if(op[p]){ int b=op[p]/2-1; int v0=4*p; for(int k=0;k<2;k++){ int i=k?B[b].second:B[b].first; if(lst[i]>=0){ X4[lst[i]]=v0+k; X4[v0+k]=lst[i]; } else fst[i]=v0+k; lst[i]=v0+k+2; } }
      for(int i=0;i<N;i++) if(fst[i]>=0){ X4[lst[i]]=fst[i]; X4[fst[i]]=lst[i]; }
      for(int v0=0;v0<4*M;v0+=2) if(X4[v0]>=0){ bool f=r.next()>>63; int w=v0; do{ if(f) op[w/4]^=1; int w2=w^1,x=X4[w2]; X4[w]=X4[w2]=f?-2:-1; w=x; }while(w!=v0); }
      for(int i=0;i<N;i++){ if(fst[i]>=0){ if(X4[fst[i]]==-2) s[i]=-s[i]; } else if(r.next()>>63) s[i]=-s[i]; }
      if(t<warm&&n*1.3>op.size()) op.resize((size_t)(n*1.4)+10,0);
    }
  }
  fprintf(stderr,"%s %d sites beta %g n %ld time %.0f s\n",model,N,beta,n,chrono::duration<double>(chrono::steady_clock::now()-t0).count());
}
