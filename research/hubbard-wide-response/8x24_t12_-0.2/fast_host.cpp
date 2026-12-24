// log psi of the response state for the QMBL verifier (python host state): batches of int8 configurations (n, 2 L), down occupations first.
// Each row is evaluated from a nearby configuration whose matrices are kept: the same row of the previous batch (Markov chains) or the
// common parent of neighbouring rows (connected configurations). A row far from both is computed from scratch. Double precision throughout.
// The bookkeeping of rows and signs follows host.cpp of the Q-10 engine.
// Fast ratios for the response state of loc.cpp: psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)), f from the local entries of G = b Phi (R Phi)^-1 R g.
// A move changes R by U K-like terms of rank r (changed columns A: the sites whose field, gate or state changes, both spins; changed rows: moved electrons and
// electrons whose own site changes class):  R' = R + U P,  S = 1 + P Phi W^-1 U,  det W' = det W det S,
//      G' = G + (b Phi W^-1 U) S^-1 P (g - Phi W^-1 R g).           So no step grows with the number of electrons except the update after an accepted move.
#include <cstdio>
#include <cstdlib>
// Two-body response on a propagator-backflow state with one determinant over both spins (pbf.cpp, mix = 1).
//   psi(x) = J(x) det W(x) [ c0 + sum_k c_k f_k(x) ],   W = R(x) Phi,   G = (b Phi) W^-1 (R g) = <c~+_a c~_b>
// f_k(x) = sum over pairs (i, j) of a displacement shell of <O_i O'_j> (Wick contraction inside the determinant), split by the states of i and j in x.
// Everything from scratch in double precision; ratios are used only for the local energy.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef int64_t I; typedef double D;
#ifndef RT
#define RT double
#endif
typedef RT S_;      // precision of the response part (compile with -DRT=float for screening)
extern "C" { void scipy_cblas_dgemm64_(int,int,int,I,I,I,D,const D*,I,const D*,I,D,D*,I); void scipy_cblas_sgemm64_(int,int,int,I,I,I,float,const float*,I,const float*,I,float,float*,I); void scipy_openblas_set_num_threads64_(int); }
static inline void gemm(int ta,int tb,I m,I n,I k,const D*A,I la,const D*B,I lb,D*C,I lc){ scipy_cblas_dgemm64_(101,ta?112:111,tb?112:111,m,n,k,1.0,A,la,B,lb,0.0,C,lc); }
static inline void gemm(int ta,int tb,I m,I n,I k,const float*A,I la,const float*B,I lb,float*C,I lc){ scipy_cblas_sgemm64_(101,ta?112:111,tb?112:111,m,n,k,1.0f,A,la,B,lb,0.0f,C,lc); }
struct Par { int L,N,K,KB,nf,nsh; D U; const int *nn,*nb,*nbB,*shell; const D *Phi,*B,*h0,*h,*w,*u,*v,*t0,*t,*e0,*e,*eta; const D *g,*bPhi; const S_ *gf,*bPf; int ns,ncl; const int *nbS,*shS,*ycl; };   // nbS: L x ns partner sites, shS: shell of a slot, ycl: class of a site  // g: nf x L x L, bPhi: nf x 2L x N
static const int NTOT=128;   // 0 oo,7 zz,14 xx,21 yy (7 each) | 28 ox(10) | 38 oz(6) | 44 n(10) 54 x(10) 64 z(6) | 70 hop(16) 86 hop*n_i(16) 102 hop*n_j(16) 118 pair hop(10)
static const int FL[4]={0,2,1,3};
static int EV[4][4],AS[4][4],OD[4][4]; static D OS[4][4];
static void tables(){ static bool done=false; if(done) return; auto kind=[](int x){return x==0?0:x==3?2:1;}; 
  for(int a=0;a<4;a++) for(int b=0;b<4;b++){ int p=kind(a),q=kind(b); bool same=a==b; int lo=std::min(p,q),hi=std::max(p,q);
      EV[a][b]= (p==1&&q==1)?(same?5:6): lo==0&&hi==0?0: lo==0&&hi==2?1: lo==2?2: lo==0?3:4;
      AS[a][b]= (p==1&&q==1)?(same?8:9): (p*3+q>4? p*3+q-1: p*3+q);
      D sa=a==1?1:a==2?-1:0,sb=b==1?1:b==2?-1:0; if(p==1&&q==1){ OD[a][b]=same?4:5; OS[a][b]=sb; } else if(q==1){ OD[a][b]=p==0?0:1; OS[a][b]=sb; } else if(p==1){ OD[a][b]=q==0?2:3; OS[a][b]=sa; } else { OD[a][b]=0; OS[a][b]=0; } }
  done=true; }
struct W1 { std::vector<S_> Rg,G,Gt,bT,Mf; std::vector<D> D0,X,R,M,Mi,T; std::vector<int> rs; void init(int L,int N,int KB){ D0.resize(2*L);X.resize(2*L);R.resize(N*KB*2);rs.resize(N*KB);Rg.resize(N*2*L);Mf.resize(N*N);M.resize(N*N);Mi.resize(N*N);G.resize(4*L*L);Gt.resize(4*L*L);bT.resize(2*L*N);} };
static bool inverse(D*a,int n,D*inv,D&l,int&s){ std::vector<int> p(n); s=1; l=0; for(int k=0;k<n;k++){ int q=k; for(int i=k+1;i<n;i++) if(fabs(a[i*n+k])>fabs(a[q*n+k])) q=i; p[k]=q; if(q!=k){ s=-s; for(int j=0;j<n;j++) std::swap(a[k*n+j],a[q*n+j]); } D v=a[k*n+k]; if(v==0) return false; if(v<0) s=-s; l+=log(fabs(v)); D ip=1/v; for(int i=k+1;i<n;i++){ D f=a[i*n+k]*=ip; if(f==0) continue; D*r=a+i*n,*t=a+k*n;
#pragma omp simd
      for(int j=k+1;j<n;j++) r[j]-=f*t[j]; } }
  if(!inv) return true; memset(inv,0,sizeof(D)*n*n); for(int i=0;i<n;i++) inv[i*n+i]=1; for(int k=0;k<n;k++) if(p[k]!=k) for(int j=0;j<n;j++) std::swap(inv[k*n+j],inv[p[k]*n+j]);
  for(int i=0;i<n;i++) for(int k=0;k<i;k++){ D f=a[i*n+k]; if(f==0) continue; for(int j=0;j<n;j++) inv[i*n+j]-=f*inv[k*n+j]; }
  for(int i=n-1;i>=0;i--){ for(int k=i+1;k<n;k++){ D f=a[i*n+k]; for(int j=0;j<n;j++) inv[i*n+j]-=f*inv[k*n+j]; } D f=1/a[i*n+i]; for(int j=0;j<n;j++) inv[i*n+j]*=f; } return true; }
// at[k] = site + L * spin. returns log|psi0|, sign; f: nf * NTOT * nsh features (may be null)
static D eval(const Par&m,const int8_t*s,const int*at,W1&w,int&sg,D*f,const D*coef,D*csum){
  const int L=m.L,N=m.N,K=m.K,KB=m.KB; const D*E=m.eta; auto Q=[&](int i){return (s[i]&1)+(s[i]>>1)-1;}; auto Z=[&](int i){return (s[i]&1)-(s[i]>>1);};
  D lj=0; std::vector<D> q(L),z(L),p(L); for(int i=0;i<L;i++){ q[i]=Q(i); z[i]=Z(i); p[i]=s[i]==0||s[i]==3; }
  for(int i=0;i<L;i++){ D a=0,b=0,c=0; const D*x=m.w+i*L,*y=m.u+i*L,*v=m.v+i*L; for(int j=0;j<L;j++){ a+=x[j]*q[j]; b+=y[j]*z[j]; c+=v[j]*p[j]; } lj+=.5*(q[i]*a+z[i]*b+p[i]*c)+m.t0[4*i+s[i]]; for(int d=0;d<K;d++) lj+=m.t[((size_t)i*K+d)*16+4*s[i]+s[m.nb[i*K+d]]]; }
  for(int t=0;t<2;t++) for(int i=0;i<L;i++){ D a=m.h0[(t*L+i)*4+s[i]],b=m.e0[(t*L+i)*4+s[i]]; for(int d=0;d<K;d++){ size_t o=((size_t)(t*L+i)*K+d)*16+4*s[i]+s[m.nb[i*K+d]]; a+=m.h[o]; b+=m.e[o]; } w.D0[t*L+i]=exp(a); w.X[t*L+i]=b; }
  memset(w.M.data(),0,sizeof(D)*N*N);
  for(int k=0;k<N;k++){ int t=at[k]/L,i=at[k]%L; const D*b=m.B+((size_t)(t*L+i)*KB)*8+4*(s[i]==3); D*o=&w.M[(size_t)k*N]; for(int d=0;d<KB;d++){ int j=m.nbB[i*KB+d]; D v=b[8*d+s[j]]*w.D0[t*L+j],v2=v*w.X[t*L+j]; w.rs[k*KB+d]=j; w.R[2*(k*KB+d)+t]=v; w.R[2*(k*KB+d)+1-t]=v2; const D*P=m.Phi+(size_t)(t*L+j)*N,*P2=m.Phi+(size_t)((1-t)*L+j)*N;
#pragma omp simd
        for(int y=0;y<N;y++) o[y]+=v*P[y]+v2*P2[y]; } }
  D ld; if(!inverse(w.M.data(),N,(f||coef)?w.Mi.data():nullptr,ld,sg)) return -1e300; if(!f&&!coef) return lj+ld;
  const int B1=NTOT*m.nsh*m.ncl,M=2*L; if(f) memset(f,0,sizeof(D)*m.nf*B1); D cs=0; static thread_local std::vector<S_> Ef; Ef.assign(E,E+L); for(int a=0;a<N*N;a++) w.Mf[a]=(S_)w.Mi[a];
  for(int F=0;F<m.nf;F++){ const S_*g=m.gf+(size_t)F*L*L; S_*Rg=w.Rg.data(); memset(Rg,0,sizeof(S_)*N*M);
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const S_*gg=g+(size_t)w.rs[k*KB+d]*L; const S_ a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; S_*o=Rg+(size_t)k*M,*o2=o+L;
#pragma omp simd
        for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o2[j]+=b*gg[j]; } }
    S_*Rt=w.G.data(); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Rt[a*N+k]=Rg[(size_t)k*M+a];
    gemm(0,0,M,N,N,m.bPf+(size_t)F*M*N,N,w.Mf.data(),N,w.bT.data(),N); const S_*T=w.bT.data();
    auto blk=[&](int c,int a,D*o){ const S_*p=T+(size_t)c*N,*p2=T+(size_t)(L+c)*N,*q=Rt+(size_t)a*N,*q2=Rt+(size_t)(L+a)*N; S_ x=0,y=0,z=0,v=0;     // o[2 sc + sa] = G[(c,sc),(a,sa)]
#pragma omp simd reduction(+:x,y,z,v)
      for(int k=0;k<N;k++){ x+=p[k]*q[k]; y+=p[k]*q2[k]; z+=p2[k]*q[k]; v+=p2[k]*q2[k]; } o[0]=x;o[1]=y;o[2]=z;o[3]=v; };
    static thread_local std::vector<D> S0,Bl; S0.resize(4*L); Bl.resize((size_t)4*L*m.ns); for(int i=0;i<L;i++){ blk(i,i,&S0[4*i]); for(int d=0;d<m.ns;d++){ int j=m.nbS[i*m.ns+d]; if(j!=i) blk(j,i,&Bl[4*(i*m.ns+d)]); else for(int e=0;e<4;e++) Bl[4*(i*m.ns+d)+e]=S0[4*i+e]; } }
    const D*cf=coef?coef+(size_t)F*B1:nullptr; D*ff=f?f+(size_t)F*B1:nullptr;
    for(int i=0;i<L;i++){ const D*g0=&S0[4*i]; const D ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); const int si=s[i];
      for(int d=0;d<m.ns;d++){ const int j=m.nbS[i*m.ns+d],sj=s[j]; const D*B=&Bl[4*(i*m.ns+d)],*h=&S0[4*j]; 
        int back=m.shS[m.ns+d]; const D*A=&Bl[4*(j*m.ns+back)];      // A[2 b + c] = G[(i,b),(j,c)]
        const D nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ee=E[i]*E[j],uu=A[0],ud=A[1],du=A[2],dd=A[3],Buu=B[0],Bud=B[1],Bdu=B[2],Bdd=B[3]; // Bda = G[(j,d),(i,a)]
        D c[9]={ni*nj-(uu*Buu+ud*Bdu+du*Bud+dd*Bdd),zi*zj-(uu*Buu-ud*Bdu-du*Bud+dd*Bdd),xi*xj-ee*(dd*Buu+du*Bdu+ud*Bud+uu*Bdd),-yi*yj-ee*(dd*Buu-du*Bdu-ud*Bud+uu*Bdd),ni*xj-E[j]*(ud*Buu+uu*Bdu+dd*Bud+du*Bdd),ni*zj-(uu*Buu-ud*Bdu+du*Bud-dd*Bdd),ni,xi,zi};
        const int ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj]; const D os=OS[si][sj]; const size_t o0=(size_t)(m.ycl[i]*m.nsh+m.shS[d])*NTOT; int ix[17]; D v[17]; int n=9; static const int O[9]={0,7,14,21,28,38,44,54,64}; for(int e=0;e<9;e++){ v[e]=c[e]; ix[e]=O[e]+(e<4?ev:(e==5||e==8)?od:as); } v[5]*=os; v[8]*=os;
        if(j!=i){ for(int sg_=0;sg_<2;sg_++){ int a=sg_,b=1-sg_; const int tt=sg_?FL[si]*4+FL[sj]:si*4+sj; const D hp=B[3*a]; v[n]=hp; ix[n++]=70+tt; v[n]=hp*g0[3*b]-g0[2*b+a]*B[2*a+b]; ix[n++]=86+tt; v[n]=hp*h[3*b]-B[2*b+a]*h[2*a+b]; ix[n++]=102+tt; }
          v[n]=Buu*Bdd-Bdu*Bud; ix[n++]=118+as; }
        if(ff) for(int e=0;e<n;e++) ff[o0+ix[e]]+=v[e]; if(cf) for(int e=0;e<n;e++) cs+=cf[o0+ix[e]]*v[e]; } } }
  if(csum) *csum=cs; return lj+ld; }
struct Rng{ uint64_t s[4]; uint64_t next(){ auto r=[](uint64_t x,int k){return (x<<k)|(x>>(64-k));}; uint64_t a=r(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45); return a; } D u(){ return (next()>>11)*0x1.0p-53; } int k(int n){ return (int)(u()*n);} };
static void place(const int8_t*s,int L,int*at){ int k=0; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) at[k++]=t*L+i; }
extern "C" {
int rk(const Par*m){ return m->nf*NTOT*m->nsh*m->ncl; }
// f0: features at x; fh: sum over connected x' of H_xx' psi0(x')/psi0(x) f(x') (diagonal included); e0: local energy of psi0. float32 output
void rfeat(const Par*mp,int n,const int8_t*conf,float*f0,float*fh,D*e0,D*l0){ tables(); const Par&m=*mp; const int L=m.L,N=m.N,P=rk(mp); scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ W1 w; w.init(L,N,m.KB); std::vector<int8_t> s(conf+(size_t)q*L,conf+(size_t)(q+1)*L); std::vector<int> at(N); place(s.data(),L,at.data()); std::vector<D> f(P),h(P); int s0,s1; D l=eval(m,s.data(),at.data(),w,s0,f.data(),nullptr,nullptr); l0[q]=l; if(f0) for(int k=0;k<P;k++) f0[(size_t)q*P+k]=(float)f[k]; if(!fh) continue; D U=0; for(int i=0;i<L;i++) U+=m.U*(s[i]==3); for(int k=0;k<P;k++) h[k]=U*f[k]; D E=U;
    for(int k=0;k<N;k++){ int t=at[k]/L,i=at[k]%L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(s[j]>>t&1) continue; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+j; D r=eval(m,s.data(),at.data(),w,s1,f.data(),nullptr,nullptr); r=-s0*s1*exp(r-l); E+=r; for(int a=0;a<P;a++) h[a]+=r*f[a]; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+i; } }
    e0[q]=E; for(int k=0;k<P;k++) fh[(size_t)q*P+k]=(float)h[k]; } }
// Metropolis on |psi|^2 with psi = psi0 (c0 + coef . f); oe: local energy, ol: log|psi|
void rrun(const Par*mp,const D*coef,D c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,D pex,int8_t*oc,D*oe,D*ol,D*info){ tables(); const Par&m=*mp; const int L=m.L,N=m.N; D acc=0,prop=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop)
  for(int q=0;q<nc;q++){ W1 w; w.init(L,N,m.KB); std::vector<int8_t> s(conf+(size_t)q*L,conf+(size_t)(q+1)*L); std::vector<int> at(N); place(s.data(),L,at.data()); Rng r; memcpy(r.s,rng+4*q,32); 
    auto lp=[&](int&sg)->D{ D c=0; D l=eval(m,s.data(),at.data(),w,sg,nullptr,coef,&c); c+=c0; if(c<0) sg=-sg; return l+log(fabs(c)); }; int sg; D cur=lp(sg);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; int s2; if(r.u()<pex){ int i=r.k(L),j=m.nn[4*i+r.k(4)]; if(!((s[i]==1&&s[j]==2)||(s[i]==2&&s[j]==1))) continue; std::swap(s[i],s[j]); std::vector<int> o=at; for(int&a:at){ int t=a/L,p=a%L; if(p==i) a=t*L+j; else if(p==j) a=t*L+i; } D l=lp(s2); if(l==l&&log(r.u()+1e-300)<2*(l-cur)){cur=l;sg=s2;acc++;} else { std::swap(s[i],s[j]); at=o; } }
        else { int k=r.k(N),t=at[k]/L,i=at[k]%L,j=m.nn[4*i+r.k(4)]; if(s[j]>>t&1) continue; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+j; D l=lp(s2); if(l==l&&log(r.u()+1e-300)<2*(l-cur)){cur=l;sg=s2;acc++;} else { s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+i; } } } };
    for(int i=0;i<burn;i++) sweep();
    for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,s.data(),L); if(ol) ol[(size_t)t*nc+q]=cur; if(!oe) continue; D E=0; for(int i=0;i<L;i++) E+=m.U*(s[i]==3); for(int k=0;k<N;k++){ int tt=at[k]/L,i=at[k]%L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(s[j]>>tt&1) continue; int s2; s[i]^=1<<tt; s[j]^=1<<tt; at[k]=tt*L+j; D l=lp(s2); E-=sg*s2*exp(l-cur); s[i]^=1<<tt; s[j]^=1<<tt; at[k]=tt*L+i; } } oe[(size_t)t*nc+q]=E; }
    memcpy(conf+(size_t)q*L,s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; }
}
// diagonal hopping: -t2 sum over the four diagonal neighbours dg; set by set_t2, zero otherwise. It enters the local energies only
static double T2=0; static std::vector<int> DG; extern "C" void set_t2(double t2,const int*dg,int n){ T2=t2; DG.assign(dg,dg+(t2!=0?n:0)); }
typedef double V8 __attribute__((vector_size(64)));
static const int RX=32;                 // most changed columns + rows
struct Fast { const Par*m; int L,N,M,KB,K,ns; std::vector<double> Tt,Bt,Q,Gl,D0,X,fq,fs,fp; std::vector<int8_t> s; std::vector<int> at,idx; double c0,cs,lpsi0; int sg0; W1 w; const double*cc; std::vector<double> cft;  // Tt,Bt: N x 2L; Q = g - Phi W^-1 R g; Gl[L][ns][4] = G[(j,sc),(i,sa)]
  std::vector<std::vector<std::pair<int,int>>> rnb,rB; int since=0;
  // move
  int nch,site[2],os[2],ns_[2]; int na,As[RX],Ac[RX]; int nr,rk_[4],rnew[4]; int r; double ratio; std::vector<double> E0,E1,F,Gn; double S[RX*RX],Si[RX*RX]; double nD[2][RX],nX[2][RX]; double csn; int csite[RX],ncs; std::vector<double> rho; std::vector<int> rhoi[4]; std::vector<double> rhov[4];
  void init(const Par*p,const double*coef,double c0_){ m=p;L=m->L;N=m->N;M=2*L;KB=m->KB;K=m->K;ns=m->ns;c0=c0_; tables(); w.init(L,N,KB); Tt.resize(N*M);Bt.resize(N*M);Q.resize(M*M);Gl.resize(4*L*ns);Gn=Gl;D0.resize(M);X.resize(M);fq.resize(L);fs.resize(L);fp.resize(L);s.resize(L);at.resize(N);idx.resize(M); E0.resize(RX*M);E1.resize(RX*M);F.resize(RX*M);
    rnb.assign(L,{});rB.assign(L,{}); for(int i=0;i<L;i++){ for(int d=0;d<K;d++) rnb[m->nb[i*K+d]].push_back({i,d}); for(int d=0;d<KB;d++) rB[m->nbB[i*KB+d]].push_back({i,d}); }
    cft.assign((size_t)m->ncl*m->nsh*16*16,0); static const int O[9]={0,7,14,21,28,38,44,54,64}; for(int y=0;y<m->ncl;y++) for(int h=0;h<m->nsh;h++) for(int a=0;a<4;a++) for(int b=0;b<4;b++){ const double*c=coef+(size_t)(y*m->nsh+h)*NTOT; double*o=&cft[(size_t)((y*m->nsh+h)*16+a*4+b)*16]; for(int e=0;e<9;e++) o[e]=c[O[e]+(e<4?EV[a][b]:(e==5||e==8)?OD[a][b]:AS[a][b])]; o[5]*=OS[a][b]; o[8]*=OS[a][b]; if(h){ for(int q=0;q<2;q++){ int t=q?FL[a]*4+FL[b]:a*4+b; o[9+3*q]=c[70+t]; o[10+3*q]=c[86+t]; o[11+3*q]=c[102+t]; } o[15]=c[118+AS[a][b]]; } }
  }
  double contract(const double*G,const int8_t*st) const { double z=0; const double*E=m->eta; for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m->nbS[i*ns+d]; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m->shS[ns+d]); const double*c=&cft[(size_t)((m->ycl[i]*m->nsh+m->shS[d])*16+st[i]*4+st[j])*16];
        const double nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ej=E[j],ee=E[i]*ej,p0=A[0]*B[0],p1=A[1]*B[2],p2=A[2]*B[1],p3=A[3]*B[3],q0=A[3]*B[0],q1=A[2]*B[2],q2=A[1]*B[1],q3=A[0]*B[3];
        z+=c[0]*(ni*nj-(p0+p1+p2+p3))+c[1]*(zi*zj-(p0-p1-p2+p3))+c[2]*(xi*xj-ee*(q0+q1+q2+q3))+c[3]*(-yi*yj-ee*(q0-q1-q2+q3))+c[4]*(ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]))+c[5]*(ni*zj-(p0-p1+p2-p3))+c[6]*ni+c[7]*xi+c[8]*zi;
        if(d) z+=c[9]*B[0]+c[10]*(B[0]*g0[3]-g0[2]*B[1])+c[11]*(B[0]*h[3]-B[2]*h[1])+c[12]*B[3]+c[13]*(B[3]*g0[0]-g0[1]*B[2])+c[14]*(B[3]*h[0]-B[1]*h[2])+c[15]*(B[0]*B[3]-B[2]*B[1]); } } return z; }
  static double q_(int x){return (x&1)+(x>>1)-1;} static double z_(int x){return (x&1)-(x>>1);} static double p_(int x){return x==0||x==3;}
  double fld(const double*h0,const double*h,int t,int i,const int8_t*st) const { double a=h0[(t*L+i)*4+st[i]]; for(int d=0;d<K;d++) a+=h[((size_t)(t*L+i)*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; return a; }
  bool refresh(){ place(s.data(),L,at.data()); return rebuild(); }
  bool rebuild(){ since=0; std::fill(idx.begin(),idx.end(),-1); for(int k=0;k<N;k++) idx[at[k]]=k; double x; lpsi0=eval(*m,s.data(),at.data(),w,sg0,nullptr,cc,&x); if(!(lpsi0>-1e299)) return false; for(int a=0;a<M;a++){ D0[a]=w.D0[a]; X[a]=w.X[a]; }   // at keeps its order, so the sign is that of the row order
    static thread_local std::vector<double> T,Rg,G; T.resize(M*N); Rg.assign(N*M,0); G.resize(M*M); gemm(0,0,M,N,N,m->Phi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Tt[k*M+a]=T[a*N+k]; 
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const double*gg=m->g+(size_t)w.rs[k*KB+d]*L; const double a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; double*o=&Rg[(size_t)k*M]; for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o[L+j]+=b*gg[j]; } }
    gemm(0,0,M,M,N,T.data(),N,Rg.data(),M,G.data(),M); for(int a=0;a<M;a++) for(int b=0;b<M;b++) Q[a*M+b]=(a/L==b/L?m->g[(size_t)(a%L)*L+b%L]:0)-G[a*M+b];
    gemm(0,0,M,N,N,m->bPhi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Bt[k*M+a]=T[a*N+k];
    for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; for(int c=0;c<2;c++) for(int a=0;a<2;a++){ double v=0; const double*t=&T[(size_t)(c*L+j)*N]; for(int k=0;k<N;k++) v+=t[k]*Rg[(size_t)k*M+a*L+i]; Gl[4*(i*ns+d)+2*c+a]=v; } }
    for(int i=0;i<L;i++){ double a=0,b=0,c=0; for(int j=0;j<L;j++){ a+=m->w[i*L+j]*q_(s[j]); b+=m->u[i*L+j]*z_(s[j]); c+=m->v[i*L+j]*p_(s[j]); } fq[i]=a;fs[i]=b;fp[i]=c; }
    cs=contract(Gl.data(),s.data()); return true; }
  // sites a, b take the states na, nb: returns psi0(x') / psi0(x) (rows keep their order)
  double propose(int a,int b,int xa,int xb,bool swap){ site[0]=a;site[1]=b;os[0]=s[a];os[1]=s[b];ns_[0]=xa;ns_[1]=xb; int8_t*st=s.data(); ncs=0; csite[ncs++]=a; csite[ncs++]=b; for(int e=0;e<2;e++) for(auto&x:rnb[site[e]]){ bool seen=false; for(int c=0;c<ncs;c++) seen|=csite[c]==x.first; if(!seen) csite[ncs++]=x.first; }
    double dj=0; for(int e=0;e<2;e++){ int i=site[e]; dj-=m->t0[4*i+st[i]]; } auto tl=[&](){ double x=0; for(int c=0;c<ncs;c++){ int i=csite[c]; for(int d=0;d<K;d++) x+=m->t[((size_t)i*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; } return x; }; dj-=tl();
    st[a]=xa;st[b]=xb; for(int e=0;e<2;e++){ int i=site[e]; dj+=m->t0[4*i+st[i]]; } dj+=tl(); for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ nD[t][c]=exp(fld(m->h0,m->h,t,csite[c],st)); nX[t][c]=fld(m->e0,m->e,t,csite[c],st); } st[a]=os[0];st[b]=os[1];
    auto quad=[&](const double*W,const std::vector<double>&f,double da,double db){ return da*f[a]+db*f[b]+.5*(da*da*W[(size_t)a*L+a]+db*db*W[(size_t)b*L+b])+da*db*W[(size_t)a*L+b]; }; dj+=quad(m->w,fq,q_(xa)-q_(os[0]),q_(xb)-q_(os[1]))+quad(m->u,fs,z_(xa)-z_(os[0]),z_(xb)-z_(os[1]))+quad(m->v,fp,p_(xa)-p_(os[0]),p_(xb)-p_(os[1]));
    nr=0; for(int t=0;t<2;t++){ int oa=os[0]>>t&1,ob=os[1]>>t&1,za=xa>>t&1,zb=xb>>t&1; if(oa!=za){ int fr=oa?a:b,to=oa?b:a; rk_[nr]=idx[t*L+fr]; rnew[nr++]=t*L+to; } else { if(oa&&(os[0]==3)!=(xa==3)){ rk_[nr]=idx[t*L+a]; rnew[nr++]=t*L+a; } if(ob&&(os[1]==3)!=(xb==3)){ rk_[nr]=idx[t*L+b]; rnew[nr++]=t*L+b; } } }
    na=2*ncs; r=na+nr; if(r>RX||ncs>RX/2){ fprintf(stderr,"fast.cpp: field range too long\n"); abort(); } memset(E0.data(),0,sizeof(double)*r*M); auto ns1=[&](int j){return j==a?xa:j==b?xb:(int)st[j];};
    for(int c=0;c<ncs;c++){ ck[c].clear();cu[c].clear();cv[c].clear(); int j=csite[c]; Ac[c]=j; Ac[c+ncs]=L+j; int x0=st[j],x1=ns1(j); double*eu=&E0[(size_t)c*M],*ed=&E0[(size_t)(c+ncs)*M]; for(int t=0;t<2;t++){ double d0=D0[t*L+j],d1=nD[t][c],y0=d0*X[t*L+j],y1=d1*nX[t][c]; for(auto&x:rB[j]){ int i=x.first,k=idx[t*L+i]; if(k<0) continue; bool ch=false; for(int q=0;q<nr;q++) ch|=rk_[q]==k; if(ch) continue; const double*bb=m->B+((size_t)(t*L+i)*KB+x.second)*8+4*(st[i]==3); double b0=bb[x0],b1=bb[x1],same=b1*d1-b0*d0,mix=b1*y1-b0*y0; double u=t?mix:same,v=t?same:mix; pushc(c,k,u,v); const double*T=&Tt[(size_t)k*M];
#pragma omp simd
          for(int z=0;z<M;z++){ eu[z]+=u*T[z]; ed[z]+=v*T[z]; } } } }
    for(int q=0;q<nr;q++) memcpy(&E0[(size_t)(na+q)*M],&Tt[(size_t)rk_[q]*M],8*M);
    for(int q=0;q<nr;q++){ rhoi[q].clear();rhov[q].clear(); int t=rnew[q]/L,i=rnew[q]%L,cl=(i==a?xa:i==b?xb:st[i])==3; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d],c=-1; for(int e=0;e<ncs;e++) if(csite[e]==j) c=e; double dd=c<0?D0[t*L+j]:nD[t][c],xx=c<0?X[t*L+j]:nX[t][c],v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+ns1(j)]*dd; rhoi[q].push_back(t*L+j);rhov[q].push_back(v); rhoi[q].push_back((1-t)*L+j);rhov[q].push_back(v*xx); }
      int o=at[rk_[q]]; t=o/L;i=o%L;cl=st[i]==3; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; double v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+st[j]]*D0[t*L+j]; rhoi[q].push_back(t*L+j);rhov[q].push_back(-v); rhoi[q].push_back((1-t)*L+j);rhov[q].push_back(-v*X[t*L+j]); } }
    for(int c=0;c<r;c++){ const double*e=&E0[(size_t)c*M]; for(int q=0;q<na;q++) S[q*r+c]=(q==c)+e[Ac[q]]; for(int q=0;q<nr;q++){ double v=0; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*e[rhoi[q][z]]; S[(na+q)*r+c]=(na+q==c)+v; } }
    // changed rows are left out of the column part, so their full change sits in rho
    memcpy(Si,S,8*r*r); double det=1; for(int k=0;k<r;k++){ int p=k; for(int i=k+1;i<r;i++) if(fabs(Si[i*r+k])>fabs(Si[p*r+k])) p=i; piv[k]=p; if(p!=k){ det=-det; for(int j=0;j<r;j++) std::swap(Si[k*r+j],Si[p*r+j]); } double d=Si[k*r+k]; det*=d; if(d==0) return ratio=0; d=1/d; for(int i=k+1;i<r;i++){ double f=Si[i*r+k]*=d; for(int j=k+1;j<r;j++) Si[i*r+j]-=f*Si[k*r+j]; } }
    return ratio=det*exp(dj); }
  int piv[RX]; std::vector<int> ck[RX]; std::vector<double> cu[RX],cv[RX]; void pushc(int c,int k,double u,double v){ ck[c].push_back(k);cu[c].push_back(u);cv[c].push_back(v); }
  // the factor c0 + c.f at the proposed configuration; needs propose() just before
  double factor(){ memset(E1.data(),0,8*(size_t)r*M); for(int c=0;c<ncs;c++){ double*eu=&E1[(size_t)c*M],*ed=&E1[(size_t)(c+ncs)*M]; for(size_t z=0;z<ck[c].size();z++){ const double u=cu[c][z],v=cv[c][z],*T=&Bt[(size_t)ck[c][z]*M];
#pragma omp simd
        for(int y=0;y<M;y++){ eu[y]+=u*T[y]; ed[y]+=v*T[y]; } } } for(int q=0;q<nr;q++) memcpy(&E1[(size_t)(na+q)*M],&Bt[(size_t)rk_[q]*M],8*M);
    for(int q=0;q<na;q++) memcpy(&F[(size_t)q*M],&Q[(size_t)Ac[q]*M],8*M); for(int q=0;q<nr;q++){ double*f=&F[(size_t)(na+q)*M]; memset(f,0,8*M); for(size_t z=0;z<rhoi[q].size();z++){ const double v=rhov[q][z],*g=&Q[(size_t)rhoi[q][z]*M];
#pragma omp simd
        for(int y=0;y<M;y++) f[y]+=v*g[y]; } }
    for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<M;j++) std::swap(F[(size_t)k*M+j],F[(size_t)piv[k]*M+j]);
    auto ax=[&](int i,int k,double f){ double*a=&F[(size_t)i*M]; const double*b=&F[(size_t)k*M];
#pragma omp simd
      for(int j=0;j<M;j++) a[j]-=f*b[j]; };
    for(int i=0;i<r;i++) for(int k=0;k<i;k++) ax(i,k,Si[i*r+k]); for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++) ax(i,k,Si[i*r+k]); double d=1/Si[i*r+i],*a=&F[(size_t)i*M]; for(int j=0;j<M;j++) a[j]*=d; }
    // transpose to have the rank index innermost
    const int W=(r+7)&~7; static thread_local std::vector<double> buf; buf.resize((size_t)2*M*32+16); double*e=(double*)(((uintptr_t)buf.data()+63)&~(uintptr_t)63),*f=e+(size_t)M*32; for(int j=0;j<M;j++){ for(int q=0;q<r;q++){ e[j*32+q]=E1[(size_t)q*M+j]; f[j*32+q]=F[(size_t)q*M+j]; } for(int q=r;q<W;q++) e[j*32+q]=f[j*32+q]=0; }
    const int nv=W/8; for(int i=0;i<L;i++){ const V8*f0=(V8*)(f+(size_t)i*32),*f1=(V8*)(f+(size_t)(L+i)*32); for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; const V8*e0=(V8*)(e+(size_t)j*32),*e1=(V8*)(e+(size_t)(L+j)*32); V8 a={},b={},c={},g={}; for(int q=0;q<nv;q++){ a+=e0[q]*f0[q]; b+=e0[q]*f1[q]; c+=e1[q]*f0[q]; g+=e1[q]*f1[q]; } double*o=&Gn[4*(i*ns+d)]; const double*p=&Gl[4*(i*ns+d)]; auto h=[](V8 x){return x[0]+x[1]+x[2]+x[3]+x[4]+x[5]+x[6]+x[7];}; o[0]=p[0]+h(a);o[1]=p[1]+h(b);o[2]=p[2]+h(c);o[3]=p[3]+h(g); } }
    int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; csn=contract(Gn.data(),st); st[site[0]]=os[0];st[site[1]]=os[1]; return c0+csn; }
  void accept(){ // after factor(): T' = T - (T U) S^-1 (P T), the same for b T; Q' = Q - (T U) S^-1 P Q
    static thread_local std::vector<double> Y; Y.resize((size_t)r*N); for(int q=0;q<na;q++) for(int k=0;k<N;k++) Y[(size_t)q*N+k]=Tt[(size_t)k*M+Ac[q]]; for(int q=0;q<nr;q++) for(int k=0;k<N;k++){ double v=0; const double*T=&Tt[(size_t)k*M]; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*T[rhoi[q][z]]; Y[(size_t)(na+q)*N+k]=v; }
    for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<N;j++) std::swap(Y[(size_t)k*N+j],Y[(size_t)piv[k]*N+j]); auto ax=[&](int i,int k,double f){ for(int j=0;j<N;j++) Y[(size_t)i*N+j]-=f*Y[(size_t)k*N+j]; }; for(int i=0;i<r;i++) for(int k=0;k<i;k++) ax(i,k,Si[i*r+k]); for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++) ax(i,k,Si[i*r+k]); double d=1/Si[i*r+i]; for(int j=0;j<N;j++) Y[(size_t)i*N+j]*=d; }
    scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E0.data(),M,1.0,Tt.data(),M); scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E1.data(),M,1.0,Bt.data(),M); scipy_cblas_dgemm64_(101,112,111,M,M,r,-1.0,E0.data(),M,F.data(),M,1.0,Q.data(),M);
    Gl.swap(Gn); cs=csn; lpsi0+=log(fabs(ratio)); if(ratio<0) sg0=-sg0; for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ D0[t*L+csite[c]]=nD[t][c]; X[t*L+csite[c]]=nX[t][c]; }
    for(int q=0;q<nr;q++) idx[at[rk_[q]]]=-1; for(int q=0;q<nr;q++){ at[rk_[q]]=rnew[q]; idx[rnew[q]]=rk_[q]; } for(int e=0;e<2;e++){ int i=site[e]; double a=q_(ns_[e])-q_(os[e]),b=z_(ns_[e])-z_(os[e]),c=p_(ns_[e])-p_(os[e]); for(int j=0;j<L;j++){ fq[j]+=a*m->w[(size_t)i*L+j]; fs[j]+=b*m->u[(size_t)i*L+j]; fp[j]+=c*m->v[(size_t)i*L+j]; } s[i]=ns_[e]; } since++; }
  double eloc(){ double E=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<(T2!=0?8:4);d++){ int j=d<4?m->nn[4*i+d]:DG[4*i+d-4]; if(s[j]>>t&1) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t),false); if(x!=0) E-=(d<4?1.0:T2)*x*factor()/a; } return E; }
};
extern "C" {
void frun(const Par*mp,const double*coef,double c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*info){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); Rng r; memcpy(r.s,rng+4*q,32);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; double x; if(r.u()<pex){ int i=r.k(L),j=mp->nn[4*i+r.k(4)]; if(!((c.s[i]==1&&c.s[j]==2)||(c.s[i]==2&&c.s[j]==1))) continue; x=c.propose(i,j,c.s[j],c.s[i],true); } else { int k=r.k(c.N),t=c.at[k]/L,i=c.at[k]%L,j=mp->nn[4*i+r.k(4)]; if(c.s[j]>>t&1) continue; x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); }
        if(!(r.u()<x*x)) continue; double f=c.factor()/(c.c0+c.cs); if(!(r.u()<f*f)) continue; acc++; c.accept(); if(c.since>=every){ double l=c.lpsi0,z=c.cs; c.rebuild(); drift=std::max(drift,std::max(fabs(l-c.lpsi0),fabs(z-c.cs)/fabs(c.c0+c.cs))); } } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,c.s.data(),L); if(ol) ol[(size_t)t*nc+q]=c.lpsi0+log(fabs(c.c0+c.cs)); if(oe) oe[(size_t)t*nc+q]=c.eloc(); } memcpy(conf+(size_t)q*L,c.s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
// raw features at x (f0) and the sum over x' of H_xx' psi0(x')/psi0(x) f(x') (fh, diagonal included), e0: local energy of psi0 alone. Same layout as loc.cpp
static void scatter(const Par&m,const double*G,const int8_t*st,double*f){ const int L=m.L,ns=m.ns; const double*E=m.eta; static const int O[9]={0,7,14,21,28,38,44,54,64}; memset(f,0,sizeof(double)*rk(&m)); for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m.nbS[i*ns+d],si=st[i],sj=st[j]; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m.shS[ns+d]); double*o=f+(size_t)(m.ycl[i]*m.nsh+m.shS[d])*NTOT;
      const double nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ej=E[j],ee=E[i]*ej,p0=A[0]*B[0],p1=A[1]*B[2],p2=A[2]*B[1],p3=A[3]*B[3],q0=A[3]*B[0],q1=A[2]*B[2],q2=A[1]*B[1],q3=A[0]*B[3],os=OS[si][sj]; const int ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj];
      o[ev]+=ni*nj-(p0+p1+p2+p3); o[7+ev]+=zi*zj-(p0-p1-p2+p3); o[14+ev]+=xi*xj-ee*(q0+q1+q2+q3); o[21+ev]+=-yi*yj-ee*(q0-q1-q2+q3); o[28+as]+=ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]); o[38+od]+=os*(ni*zj-(p0-p1+p2-p3)); o[44+as]+=ni; o[54+as]+=xi; o[64+od]+=os*zi;
      if(d){ int a=si*4+sj,b=FL[si]*4+FL[sj]; o[70+a]+=B[0]; o[86+a]+=B[0]*g0[3]-g0[2]*B[1]; o[102+a]+=B[0]*h[3]-B[2]*h[1]; o[70+b]+=B[3]; o[86+b]+=B[3]*g0[0]-g0[1]*B[2]; o[102+b]+=B[3]*h[0]-B[1]*h[2]; o[118+as]+=B[0]*B[3]-B[2]*B[1]; } } } (void)O; }
void ffeat(const Par*mp,const double*coef,int n,const int8_t*conf,float*f0,float*fh,double*e0){ const int L=mp->L,P=rk(mp); scipy_openblas_set_num_threads64_(1); tables();
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,1.0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); std::vector<double> f(P),h(P); scatter(*mp,c.Gl.data(),c.s.data(),f.data()); double U=0; for(int i=0;i<L;i++) U+=mp->U*(c.s[i]==3); double E=U; for(int k=0;k<P;k++){ f0[(size_t)q*P+k]=(float)f[k]; h[k]=U*f[k]; } std::vector<int8_t> y(c.s);
    for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<(T2!=0?8:4);d++){ int j=d<4?mp->nn[4*i+d]:DG[4*i+d-4]; if(c.s[j]>>t&1) continue; double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); if(x==0) continue; c.factor(); if(d>3) x*=T2; y[i]^=1<<t; y[j]^=1<<t; scatter(*mp,c.Gn.data(),y.data(),f.data()); y[i]^=1<<t; y[j]^=1<<t; E-=x; for(int k=0;k<P;k++) h[k]-=x*f[k]; } e0[q]=E; for(int k=0;k<P;k++) fh[(size_t)q*P+k]=(float)h[k]; } }
}
#include <memory>
#include <cstdio>
#include <cstdlib>
static inline int up(int s){return s&1;} static inline int dn(int s){return (s>>1)&1;}
struct Host { Par p; std::vector<std::vector<double>> store; std::vector<double> coef; double c0; std::vector<std::unique_ptr<Fast>> slot; std::vector<std::vector<int8_t>> last, older; std::vector<int> age, osg; std::vector<std::unique_ptr<Fast>> loc; long full=0,step=0,near_=0; int refresh_every=200; };
static inline int differ(int L, const int8_t* a, const int8_t* b, int* at, int most) { int n = 0; int i = 0; for (; i + 8 <= L; i += 8) { uint64_t u, v; memcpy(&u, a + i, 8); memcpy(&v, b + i, 8); if (u != v) for (int j = i; j < i + 8; j++) if (a[j] != b[j]) { if (n < most) at[n] = j; if (++n > most) return n; } } for (; i < L; i++) if (a[i] != b[i]) { if (n < most) at[n] = i; if (++n > most) return n; } return n; }
static bool movable(int oa, int ob, int na, int nb) { return up(oa) + up(ob) == up(na) + up(nb) && dn(oa) + dn(ob) == dn(na) + dn(nb); }
struct Val { double l; int sg; };
static int csign(const Fast& c) { return c.sg0 * (c.c0 + c.cs < 0 ? -1 : 1); }
static bool near_value(Fast& c, const int8_t* y, Val& o) { int at[2]; int n = differ(c.L, c.s.data(), y, at, 2); if (n > 2 || n == 1) return false; if (n == 0) { o = {(c.lpsi0+log(fabs(c.c0+c.cs))), csign(c)}; return true; }
  if (!movable(c.s[at[0]], c.s[at[1]], y[at[0]], y[at[1]])) return false; double r = c.propose(at[0], at[1], y[at[0]], y[at[1]], false); if (r == 0) { o = {-INFINITY, 1}; return true; } double f = c.factor();
  int sg = c.sg0 * (r < 0 ? -1 : 1) * (f < 0 ? -1 : 1); o = {c.lpsi0 + log(fabs(r)) + log(fabs(f)), sg}; return true; }   // rows keep their place; the sign convention orders electrons by site
static int ordersign(const Fast& c) { int s = 1; const std::vector<int>& q = c.at; int N = q.size(); std::vector<int> rank(N); std::vector<std::pair<int, int>> v(N); for (int i = 0; i < N; i++) v[i] = {q[i], i}; std::sort(v.begin(), v.end()); for (int i = 0; i < N; i++) rank[v[i].second] = i; std::vector<char> seen(N, 0); for (int i = 0; i < N; i++) if (!seen[i]) { int l = 0, j = i; while (!seen[j]) { seen[j] = 1; j = rank[j]; l++; } if (!(l & 1)) s = -s; } return s; }
// parity of the electrons between the two sites of a move, for every spin that moved
static int hopsign(const Fast& c, const int8_t* y) { int at[2]; if (differ(c.L, c.s.data(), y, at, 2) != 2) return 1; int k = 0; for (int t = 0; t < 2; t++) if (((c.s[at[0]] ^ y[at[0]]) >> t) & 1) for (int i = at[0] + 1; i < at[1]; i++) k += (y[i] >> t) & 1; return k & 1 ? -1 : 1; }
extern "C" {
Host* host_new(const Par* p, const double* coef, double c0) { Host* h = new Host; h->p = *p; h->c0 = c0; h->coef.assign(coef, coef + rk(p)); tables(); return h; }      // the arrays stay with Python
void host_stats(Host* h, long* o) { o[0] = h->full; o[1] = h->step; o[2] = h->near_; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); int L = h->p.L; std::vector<int8_t> S((size_t)n * L); int nt = omp_get_max_threads(); if ((int)h->loc.size() < nt) h->loc.resize(nt);
  const int NS = 512; if (h->slot.empty()) { h->slot.resize(NS); h->last.resize(NS); h->older.resize(NS); h->age.assign(NS, 0); h->osg.assign(NS, 1); }
  // rows that look like one Markov chain each: small batches; anything else goes by common parents
  bool chains = n <= NS; long full = 0, step = 0, nr = 0;
  #pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
  auto put = [&](int64_t r, Val v, int extra) { out[2 * r] = v.l; out[2 * r + 1] = v.sg * extra < 0 ? M_PI : 0.0; };
  auto fresh = [&](std::unique_ptr<Fast>& c, const int8_t* y) { if (!c) { c.reset(new Fast); c->cc = h->coef.data(); c->init(&h->p, h->coef.data(), h->c0); } memcpy(c->s.data(), y, L); return c->refresh(); };
  if (chains) {      // does the batch hold connected configurations of one parent instead?  rows 0..2 close to each other
    int at[4]; if (n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4) chains = false; }
  if (chains) {
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : full, step, nr)
    for (int64_t r = 0; r < n; r++) { auto& c = h->slot[r]; auto &la = h->last[r], &lb = h->older[r]; int w2[3]; auto keep = [&](const int8_t* q) { lb.swap(la); la.assign(q, q + L); }; const int8_t* y = &S[r * L]; Val v; bool ok = false;
      if (c) { ok = near_value(*c, y, v); if (ok) { nr++; if (memcmp(c->s.data(), y, L)) keep(y); }
        else for (int w = 0; w < 2 && !ok; w++) { auto& q = w ? lb : la;                       // the chain has moved to one of the last two configurations asked for
          if (q.empty() || differ(L, q.data(), y, w2, 2) > 2 || !memcmp(c->s.data(), q.data(), L) || !near_value(*c, q.data(), v)) continue;
          h->osg[r] *= hopsign(*c, q.data()); c->accept(); step++; if (++h->age[r] >= h->refresh_every) { c->refresh(); h->age[r] = 0; h->osg[r] = ordersign(*c); }
          la.clear(); lb.clear(); ok = near_value(*c, y, v); if (ok && memcmp(c->s.data(), y, L)) keep(y); } }
      if (!ok) { full++; bool good = fresh(c, y); h->age[r] = 0; la.clear(); lb.clear(); v = {good ? (c->lpsi0+log(fabs(c->c0+c->cs))) : -INFINITY, good ? csign(*c) : 1}; if (!good) { put(r, v, 1); c.reset(); la.clear(); continue; } h->osg[r] = ordersign(*c); }
      put(r, v, h->osg[r] * hopsign(*c, y)); } }
  else {
    #pragma omp parallel reduction(+ : full, nr)
    { auto& c = h->loc[omp_get_thread_num()]; bool have = false; int osg = 1; std::vector<int8_t> par(L);
      #pragma omp for schedule(dynamic, 1536)
      for (int64_t r = 0; r < n; r++) { const int8_t* y = &S[r * L]; Val v; if (have && near_value(*c, y, v)) { nr++; put(r, v, osg * hopsign(*c, y)); continue; }
        const int8_t* p = y; if (r + 2 < n) { const int8_t *a = y, *b = y + L, *d = y + 2 * L; for (int i = 0; i < L; i++) par[i] = a[i] == b[i] || a[i] == d[i] ? a[i] : b[i]; int at[2]; if (differ(L, par.data(), a, at, 2) <= 2 && differ(L, par.data(), b, at, 2) <= 2 && differ(L, par.data(), d, at, 2) <= 2) { int nu = 0, nd = 0; for (int i = 0; i < L; i++) { nu += up(par[i]); nd += dn(par[i]); } if (nu + nd == h->p.N && nu * 2 == h->p.N) p = par.data(); } }
        full++; have = fresh(c, p); if (have) osg = ordersign(*c); if (!have || !near_value(*c, y, v)) { have = fresh(c, y); full++; if (!have) { put(r, {-INFINITY, 1}, 1); continue; } osg = ordersign(*c); v = {(c->lpsi0+log(fabs(c->c0+c->cs))), csign(*c)}; } put(r, v, osg * hopsign(*c, y)); } } }
  h->full += full; h->step += step; h->near_ += nr; }
}
