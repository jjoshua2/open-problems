// log phi for the QMBL verifier (python host state):  phi(x) = psi(x) (1 + alpha (E_loc(x) - E0)),  E_loc = H psi / psi,  psi = J det[R(x) Phi] (c0 + c.f(G)).
// One energy correction (Lanczos step) on the determinant with a two-body response. Every amplitude is computed from scratch at its own configuration: psi in double precision,
// the ratios psi(x')/psi(x) of the local energy from low-rank updates (single precision with AVX-512, else double precision with fast.cpp).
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
    static thread_local std::vector<D> S0,Bl; S0.resize(4*L); Bl.resize((size_t)4*L*m.ns); for(int i=0;i<L;i++){ blk(i,i,&S0[4*i]); for(int d=0;d<m.ns;d++){ int j=m.nbS[i*m.ns+d]; if(j<0) continue; if(j!=i) blk(j,i,&Bl[4*(i*m.ns+d)]); else for(int e=0;e<4;e++) Bl[4*(i*m.ns+d)+e]=S0[4*i+e]; } }
    const D*cf=coef?coef+(size_t)F*B1:nullptr; D*ff=f?f+(size_t)F*B1:nullptr;
    for(int i=0;i<L;i++){ const D*g0=&S0[4*i]; const D ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); const int si=s[i];
      for(int d=0;d<m.ns;d++){ const int j=m.nbS[i*m.ns+d]; if(j<0) continue; const int sj=s[j]; const D*B=&Bl[4*(i*m.ns+d)],*h=&S0[4*j]; 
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
    for(int k=0;k<N;k++){ int t=at[k]/L,i=at[k]%L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(j<0||(s[j]>>t&1)) continue; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+j; D r=eval(m,s.data(),at.data(),w,s1,f.data(),nullptr,nullptr); r=-s0*s1*exp(r-l); E+=r; for(int a=0;a<P;a++) h[a]+=r*f[a]; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+i; } }
    e0[q]=E; for(int k=0;k<P;k++) fh[(size_t)q*P+k]=(float)h[k]; } }
// Metropolis on |psi|^2 with psi = psi0 (c0 + coef . f); oe: local energy, ol: log|psi|
void rrun(const Par*mp,const D*coef,D c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,D pex,int8_t*oc,D*oe,D*ol,D*info){ tables(); const Par&m=*mp; const int L=m.L,N=m.N; D acc=0,prop=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop)
  for(int q=0;q<nc;q++){ W1 w; w.init(L,N,m.KB); std::vector<int8_t> s(conf+(size_t)q*L,conf+(size_t)(q+1)*L); std::vector<int> at(N); place(s.data(),L,at.data()); Rng r; memcpy(r.s,rng+4*q,32); 
    auto lp=[&](int&sg)->D{ D c=0; D l=eval(m,s.data(),at.data(),w,sg,nullptr,coef,&c); c+=c0; if(c<0) sg=-sg; return l+log(fabs(c)); }; int sg; D cur=lp(sg);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; int s2; if(r.u()<pex){ int i=r.k(L),j=m.nn[4*i+r.k(4)]; if(j<0) continue; if(!((s[i]==1&&s[j]==2)||(s[i]==2&&s[j]==1))) continue; std::swap(s[i],s[j]); std::vector<int> o=at; for(int&a:at){ int t=a/L,p=a%L; if(p==i) a=t*L+j; else if(p==j) a=t*L+i; } D l=lp(s2); if(l==l&&log(r.u()+1e-300)<2*(l-cur)){cur=l;sg=s2;acc++;} else { std::swap(s[i],s[j]); at=o; } }
        else { int k=r.k(N),t=at[k]/L,i=at[k]%L,j=m.nn[4*i+r.k(4)]; if(j<0||(s[j]>>t&1)) continue; s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+j; D l=lp(s2); if(l==l&&log(r.u()+1e-300)<2*(l-cur)){cur=l;sg=s2;acc++;} else { s[i]^=1<<t; s[j]^=1<<t; at[k]=t*L+i; } } } };
    for(int i=0;i<burn;i++) sweep();
    for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,s.data(),L); if(ol) ol[(size_t)t*nc+q]=cur; if(!oe) continue; D E=0; for(int i=0;i<L;i++) E+=m.U*(s[i]==3); for(int k=0;k<N;k++){ int tt=at[k]/L,i=at[k]%L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(j<0||(s[j]>>tt&1)) continue; int s2; s[i]^=1<<tt; s[j]^=1<<tt; at[k]=tt*L+j; D l=lp(s2); E-=sg*s2*exp(l-cur); s[i]^=1<<tt; s[j]^=1<<tt; at[k]=tt*L+i; } } oe[(size_t)t*nc+q]=E; }
    memcpy(conf+(size_t)q*L,s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; }
}

#ifdef __AVX512F__
// Single-precision AVX-512 engine of the response state of loc.cpp on the open 6 x 16 strip (site = 16 X + Y, one register per X).
// Same formulas as fast.cpp; R_old T = 1 and R_old Q = 0 remove the old rows.
#include <immintrin.h>
#include <cstdio>
#include <cstdlib>
typedef __m512 V;
static const int RM_=32,LL=96,MM=192,SE=224,SG=128;
#define LD _mm512_load_ps
#define LU _mm512_loadu_ps
#define ST _mm512_store_ps
#define SET _mm512_set1_ps
#define FM _mm512_fmadd_ps
#define FN _mm512_fnmadd_ps
#define MU _mm512_mul_ps
#define AD _mm512_add_ps
#define SU _mm512_sub_ps
struct Al { std::vector<float> v; float*p=nullptr; float*a(size_t n){ v.assign(n+48,0.f); return p=(float*)(((uintptr_t)v.data()+63)&~(uintptr_t)63); } };
static inline V vexp(V x){ const V ln2=SET(0.693147180559945f); V n=_mm512_roundscale_ps(MU(x,SET(1.44269504088896f)),0x08); V f=FN(n,SET(0.693359375f),x); f=FN(n,SET(-2.12194440e-4f),f); (void)ln2; V p=SET(1.f/5040); p=FM(p,f,SET(1.f/720)); p=FM(p,f,SET(1.f/120)); p=FM(p,f,SET(1.f/24)); p=FM(p,f,SET(1.f/6)); p=FM(p,f,SET(.5f)); p=FM(p,f,SET(1.f)); p=FM(p,f,SET(1.f)); return _mm512_scalef_ps(p,n); }
// tables in single precision, shared by all chains
struct Tab { const Par*m; std::vector<float> B,h0,h,e0,e,t0,t,cfp; std::vector<std::vector<std::pair<int,int>>> rnb,rB;
  void make(const Par*p,const double*coef){ m=p; const int L=p->L,K=p->K,KB=p->KB,ns=p->ns; auto cp=[](std::vector<float>&o,const double*a,size_t n){ o.resize(n); for(size_t i=0;i<n;i++) o[i]=(float)a[i]; }; cp(B,p->B,(size_t)2*L*KB*8); cp(h0,p->h0,2*L*4); cp(e0,p->e0,2*L*4); cp(h,p->h,(size_t)2*L*K*16); cp(e,p->e,(size_t)2*L*K*16); cp(t0,p->t0,L*4); cp(t,p->t,(size_t)L*K*16);
    rnb.assign(L,{}); rB.assign(L,{}); for(int i=0;i<L;i++){ for(int d=0;d<K;d++){ bool z=true; for(int c=0;c<16&&z;c++) z=p->t[((size_t)i*K+d)*16+c]==0&&p->h[((size_t)i*K+d)*16+c]==0&&p->h[((size_t)(L+i)*K+d)*16+c]==0&&p->e[((size_t)i*K+d)*16+c]==0&&p->e[((size_t)(L+i)*K+d)*16+c]==0; if(!z) rnb[p->nb[i*K+d]].push_back({i,d}); }
      for(int d=0;d<KB;d++){ bool z=true; for(int c=0;c<8&&z;c++) z=p->B[((size_t)i*KB+d)*8+c]==0&&p->B[((size_t)(L+i)*KB+d)*8+c]==0; if(!z) rB[p->nbB[i*KB+d]].push_back({i,d}); } }
    static const int O[9]={0,7,14,21,28,38,44,54,64}; cfp.assign((size_t)L*ns*16*16,0.f); for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=p->nbS[i*ns+d]; if(j<0) continue; int h_=p->shS[d]; const double*c=coef+(size_t)(p->ycl[i]*p->nsh+h_)*NTOT; double Ei=p->eta[i],Ej=p->eta[j]; for(int a=0;a<4;a++) for(int b=0;b<4;b++){ double o[16]={0}; for(int e_=0;e_<9;e_++) o[e_]=c[O[e_]+(e_<4?EV[a][b]:(e_==5||e_==8)?OD[a][b]:AS[a][b])]; o[5]*=OS[a][b]; o[8]*=OS[a][b]; if(h_){ for(int q=0;q<2;q++){ int tt=q?FL[a]*4+FL[b]:a*4+b; o[9+3*q]=c[70+tt]; o[10+3*q]=c[86+tt]; o[11+3*q]=c[102+tt]; } o[15]=c[118+AS[a][b]]; }
          o[2]*=Ei*Ej; o[3]*=Ei*Ej; o[4]*=Ej; o[7]*=Ei; for(int e_=0;e_<16;e_++) cfp[((size_t)(i*ns+d)*16+a*4+b)*16+e_]=(float)o[e_]; } } }
};
static const int DLT[5]={0,16,-16,1,-1};
static inline void acc2(const float*T,const int*k,const float*u,const float*v,int n,float*eu,float*ev){ for(int b=0;b<MM;b+=64){ V a0=_mm512_setzero_ps(),a1=a0,a2=a0,a3=a0,c0=a0,c1=a0,c2=a0,c3=a0; for(int z=0;z<n;z++){ const float*p=T+(size_t)k[z]*MM+b; V x=SET(u[z]),y=SET(v[z]),t0=LD(p),t1=LD(p+16),t2=LD(p+32),t3=LD(p+48); a0=FM(x,t0,a0);a1=FM(x,t1,a1);a2=FM(x,t2,a2);a3=FM(x,t3,a3);c0=FM(y,t0,c0);c1=FM(y,t1,c1);c2=FM(y,t2,c2);c3=FM(y,t3,c3); } ST(eu+b,a0);ST(eu+b+16,a1);ST(eu+b+32,a2);ST(eu+b+48,a3);ST(ev+b,c0);ST(ev+b+16,c1);ST(ev+b+32,c2);ST(ev+b+48,c3); } }
static inline void cp12(float*o,const float*a){ for(int b=0;b<MM;b+=16) ST(o+b,LD(a+b)); }
static inline float dot12(const float*a,const float*b){ V x=_mm512_setzero_ps(),y=x,z=x; for(int i=0;i<MM;i+=48){ x=FM(LD(a+i),LD(b+i),x); y=FM(LD(a+i+16),LD(b+i+16),y); z=FM(LD(a+i+32),LD(b+i+32),z); } return _mm512_reduce_add_ps(AD(AD(x,y),z)); }
// O[q] (+)= sum_p A[q*la+p] F[p], rows of MM floats, F by pointers
template<int nq> static inline void kern(float*O,int so,const float*A,int la,const float*const*F,int np,int b,bool add,bool neg){ V a[nq][3]; for(int q=0;q<nq;q++) for(int z=0;z<3;z++) a[q][z]=add?LD(O+(size_t)q*so+b+16*z):_mm512_setzero_ps(); for(int p=0;p<np;p++){ const float*f=F[p]+b; V x=LD(f),y=LD(f+16),w=LD(f+32); for(int q=0;q<nq;q++){ V c=SET(A[(size_t)q*la+p]); if(neg){ a[q][0]=FN(c,x,a[q][0]);a[q][1]=FN(c,y,a[q][1]);a[q][2]=FN(c,w,a[q][2]); } else { a[q][0]=FM(c,x,a[q][0]);a[q][1]=FM(c,y,a[q][1]);a[q][2]=FM(c,w,a[q][2]); } } } for(int q=0;q<nq;q++) for(int z=0;z<3;z++) ST(O+(size_t)q*so+b+16*z,a[q][z]); }
static inline void mm(float*O,int so,int nr,const float*A,int la,const float*const*F,int np,bool add,bool neg){ for(int b=0;b<MM;b+=48){ int q=0; for(;q+8<=nr;q+=8) kern<8>(O+(size_t)q*so,so,A+(size_t)q*la,la,F,np,b,add,neg); if(q+4<=nr){ kern<4>(O+(size_t)q*so,so,A+(size_t)q*la,la,F,np,b,add,neg); q+=4; } if(q+2<=nr){ kern<2>(O+(size_t)q*so,so,A+(size_t)q*la,la,F,np,b,add,neg); q+=2; } if(q<nr) kern<1>(O+(size_t)q*so,so,A+(size_t)q*la,la,F,np,b,add,neg); } }
static double inv32(float*A,int r){ int p[RM_]; double det=1; const int nv=(r+15)/16; for(int k=0;k<r;k++){ int q=k; for(int i=k+1;i<r;i++) if(fabsf(A[i*32+k])>fabsf(A[q*32+k])) q=i; p[k]=q; if(q!=k){ det=-det; for(int z=0;z<nv;z++){ V a=LD(A+k*32+16*z),b=LD(A+q*32+16*z); ST(A+k*32+16*z,b); ST(A+q*32+16*z,a); } } float d=A[k*32+k]; det*=d; if(d==0) return 0; A[k*32+k]=1; V id=SET(1/d); for(int z=0;z<nv;z++) ST(A+k*32+16*z,MU(id,LD(A+k*32+16*z))); V k0=LD(A+k*32),k1=LD(A+k*32+16); for(int i=0;i<r;i++) if(i!=k){ V f=SET(A[i*32+k]); A[i*32+k]=0; ST(A+i*32,FN(f,k0,LD(A+i*32))); if(nv>1) ST(A+i*32+16,FN(f,k1,LD(A+i*32+16))); } }
  for(int k=r-1;k>=0;k--) if(p[k]!=k) for(int i=0;i<r;i++) std::swap(A[i*32+k],A[i*32+p[k]]); return det; }
struct FR { bool wantrow=false; double rrow=0; const Par*m; const Tab*T; int L,N,KB,K; Al a_[12]; float *Tt,*Bt,*Q,*Gl,*Gn,*Cf,*E0,*E1,*Z,*Fr,*Sm,*Rho; float D0[192],X[192]; std::vector<int8_t> s; std::vector<int> at,idx; std::vector<double> fq,fs,fp; double c0,cs,csn,lpsi0; int sg0,since; W1 w; const double*cc;
  int site[2],os[2],ns_[2],ncs,csite[RM_],na,nr,r,rk_[4],rnew[4]; double ratio; int Ac[RM_]; int ck[16][64],cn[16]; float cu[16][64],cv[16][64]; float nD[2][16],nX[2][16]; int ri[4][128]; float rv[4][128]; int rn[4];
  void init(const Par*p,const Tab*t,const double*coef,double c0_){ m=p;T=t;cc=coef;c0=c0_;L=p->L;N=p->N;KB=p->KB;K=p->K; if(L!=LL||p->ns!=5||N>96) abort(); if((int)s.size()!=L){ Tt=a_[0].a(N*MM);Bt=a_[1].a(N*MM);Q=a_[2].a(MM*MM);Gl=a_[3].a(5*4*SG)+16;Gn=a_[4].a(5*4*SG)+16;Cf=a_[5].a(5*16*LL);E0=a_[6].a(RM_*MM);E1=a_[7].a(RM_*SE)+16;Z=a_[8].a(RM_*MM);Fr=a_[9].a(4*MM);Sm=a_[10].a(32*32);Rho=a_[11].a(4*MM); s.resize(L);at.resize(N);idx.resize(MM);fq.resize(L);fs.resize(L);fp.resize(L);w.init(L,N,KB); } }
  static double q_(int x){return (x&1)+(x>>1)-1;} static double z_(int x){return (x&1)-(x>>1);} static double p_(int x){return x==0||x==3;}
  void setc(int i,int d,const int8_t*st){ int j=m->nbS[i*5+d]; if(j<0) return; const float*c=&T->cfp[((size_t)(i*5+d)*16+st[i]*4+st[j])*16]; float*o=Cf+(size_t)d*16*LL+i; const __m512i ix=_mm512_setr_epi32(0,96,192,288,384,480,576,672,768,864,960,1056,1152,1248,1344,1440); _mm512_i32scatter_ps(o,ix,LU(c),4); }
  void setpair(const int8_t*st){ for(int e=0;e<2;e++){ int i=site[e]; setc(i,0,st); for(int d=1;d<5;d++){ setc(i,d,st); int j=m->nbS[i*5+d]; if(j>=0) setc(j,m->shS[5+d],st); } } }
  double contract(const float*G) const { double tot=0; V sum=_mm512_setzero_ps(); for(int d=0;d<5;d++){ const int dl=DLT[d],bk=m->shS[5+d]; const float*C=Cf+(size_t)d*16*LL; V acc=_mm512_setzero_ps(); for(int i=0;i<LL;i+=16){ const V g0=LD(G+i),g1=LD(G+SG+i),g2=LD(G+2*SG+i),g3=LD(G+3*SG+i); const float*gj=G+i+dl; const V h0=LU(gj),h1=LU(gj+SG),h2=LU(gj+2*SG),h3=LU(gj+3*SG); const float*gb=G+(size_t)d*4*SG+i,*ga=G+(size_t)bk*4*SG+i+dl; const V B0=LD(gb),B1=LD(gb+SG),B2=LD(gb+2*SG),B3=LD(gb+3*SG),A0=LU(ga),A1=LU(ga+SG),A2=LU(ga+2*SG),A3=LU(ga+3*SG); auto c=[&](int e){ return LD(C+(size_t)e*LL+i); };
        const V ni=AD(g0,g3),zi=SU(g0,g3),xi=AD(g2,g1),yi=SU(g2,g1),nj=AD(h0,h3),zj=SU(h0,h3),xj=AD(h2,h1),yj=SU(h2,h1),p0=MU(A0,B0),p1=MU(A1,B2),p2=MU(A2,B1),p3=MU(A3,B3),q0=MU(A3,B0),q1=MU(A2,B2),q2=MU(A1,B1),q3=MU(A0,B3);
        const V p03=AD(p0,p3),p12=AD(p1,p2),q03=AD(q0,q3),q12=AD(q1,q2); acc=FM(c(0),SU(MU(ni,nj),AD(p03,p12)),acc); acc=FM(c(1),SU(MU(zi,zj),SU(p03,p12)),acc); acc=FM(c(2),SU(MU(xi,xj),AD(q03,q12)),acc); acc=FN(c(3),AD(MU(yi,yj),SU(q03,q12)),acc);
        V t4=FM(A1,B0,FM(A0,B2,FM(A3,B1,MU(A2,B3)))); acc=FM(c(4),SU(MU(ni,xj),t4),acc); acc=FM(c(5),SU(MU(ni,zj),AD(SU(p0,p1),SU(p2,p3))),acc); acc=FM(c(6),ni,acc); acc=FM(c(7),xi,acc); acc=FM(c(8),zi,acc);
        if(d){ acc=FM(c(9),B0,acc); acc=FM(c(10),SU(MU(B0,g3),MU(g2,B1)),acc); acc=FM(c(11),SU(MU(B0,h3),MU(B2,h1)),acc); acc=FM(c(12),B3,acc); acc=FM(c(13),SU(MU(B3,g0),MU(g1,B2)),acc); acc=FM(c(14),SU(MU(B3,h0),MU(B1,h2)),acc); acc=FM(c(15),SU(MU(B0,B3),MU(B2,B1)),acc); } } sum=AD(sum,acc); } tot=_mm512_reduce_add_ps(sum); return tot; }
  bool refresh(){ place(s.data(),L,at.data()); return rebuild(); }
  bool rebuild(){ since=0; std::fill(idx.begin(),idx.end(),-1); for(int k=0;k<N;k++) idx[at[k]]=k; double x; lpsi0=eval(*m,s.data(),at.data(),w,sg0,nullptr,cc,&x); if(!(lpsi0>-1e299)) return false; const int M=MM; for(int a=0;a<M;a++){ D0[a]=(float)w.D0[a]; X[a]=(float)w.X[a]; }
    static thread_local std::vector<double> t,Rg,G; t.resize(M*N); Rg.assign(N*M,0); G.resize(M*M); gemm(0,0,M,N,N,m->Phi,N,w.Mi.data(),N,t.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Tt[(size_t)k*M+a]=(float)t[(size_t)a*N+k];
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const double*gg=m->g+(size_t)w.rs[k*KB+d]*L; const double a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; if(a==0&&b==0) continue; double*o=&Rg[(size_t)k*M]; for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o[L+j]+=b*gg[j]; } }
    gemm(0,0,M,M,N,t.data(),N,Rg.data(),M,G.data(),M); for(int a=0;a<M;a++) for(int b=0;b<M;b++) Q[(size_t)a*M+b]=(float)((a/L==b/L?m->g[(size_t)(a%L)*L+b%L]:0)-G[(size_t)a*M+b]);
    gemm(0,0,M,N,N,m->bPhi,N,w.Mi.data(),N,t.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Bt[(size_t)k*M+a]=(float)t[(size_t)a*N+k];
    static thread_local std::vector<double> Rt; Rt.resize(M*N); for(int k=0;k<N;k++) for(int a=0;a<M;a++) Rt[(size_t)a*N+k]=Rg[(size_t)k*M+a];
    memset(Gl-16,0,sizeof(float)*5*4*SG); for(int i=0;i<L;i++) for(int d=0;d<5;d++){ int j=m->nbS[i*5+d]; if(j<0) continue; for(int c=0;c<2;c++) for(int a=0;a<2;a++){ double v=0; const double*p=&t[(size_t)(c*L+j)*N],*q=&Rt[(size_t)(a*L+i)*N]; for(int k=0;k<N;k++) v+=p[k]*q[k]; Gl[(size_t)(d*4+2*c+a)*SG+i]=(float)v; } }
    for(int i=0;i<L;i++){ double a=0,b=0,c=0; for(int j=0;j<L;j++){ a+=m->w[i*L+j]*q_(s[j]); b+=m->u[i*L+j]*z_(s[j]); c+=m->v[i*L+j]*p_(s[j]); } fq[i]=a;fs[i]=b;fp[i]=c; }
    memset(Cf,0,sizeof(float)*5*16*LL); for(int i=0;i<L;i++) for(int d=0;d<5;d++) setc(i,d,s.data()); cs=x; return true; }
  double propose(int a,int b,int xa,int xb){ site[0]=a;site[1]=b;os[0]=s[a];os[1]=s[b];ns_[0]=xa;ns_[1]=xb; int8_t*st=s.data(); ncs=0; csite[ncs++]=a; csite[ncs++]=b; for(int e=0;e<2;e++) for(auto&x:T->rnb[site[e]]){ bool seen=false; for(int c=0;c<ncs;c++) seen|=csite[c]==x.first; if(!seen) csite[ncs++]=x.first; }
    if(2*ncs+4>RM_||ncs>16){ fprintf(stderr,"range\n"); abort(); }
    double dj=0; const float*t0=T->t0.data(),*tt=T->t.data(); float jl=0; auto tl=[&](){ float x=t0[4*a+st[a]]+t0[4*b+st[b]]; for(int c=0;c<ncs;c++){ int i=csite[c]; const float*q=tt+(size_t)i*K*16+4*st[i]; const int*nb=m->nb+i*K; for(int d=0;d<K;d++) x+=q[16*d+st[nb[d]]]; } return x; }; jl-=tl(); st[a]=xa;st[b]=xb; jl+=tl();
    alignas(64) float fv[32]; for(int t=0;t<2;t++) for(int c=0;c<ncs;c++){ int i=csite[c],o=t*L+i; float f=T->h0[o*4+st[i]],g=T->e0[o*4+st[i]]; const float*hh=&T->h[(size_t)o*K*16+4*st[i]],*ee=&T->e[(size_t)o*K*16+4*st[i]]; const int*nb=m->nb+i*K; for(int d=0;d<K;d++){ int u=16*d+st[nb[d]]; f+=hh[u]; g+=ee[u]; } fv[t*16+c]=f; nX[t][c]=g; } st[a]=os[0];st[b]=os[1]; for(int t=0;t<2;t++) _mm512_storeu_ps(nD[t],vexp(LD(fv+16*t)));
    auto quad=[&](const double*W,const std::vector<double>&f,double da,double db){ return da*f[a]+db*f[b]+.5*(da*da*W[(size_t)a*L+a]+db*db*W[(size_t)b*L+b])+da*db*W[(size_t)a*L+b]; }; dj=jl+quad(m->w,fq,q_(xa)-q_(os[0]),q_(xb)-q_(os[1]))+quad(m->u,fs,z_(xa)-z_(os[0]),z_(xb)-z_(os[1]))+quad(m->v,fp,p_(xa)-p_(os[0]),p_(xb)-p_(os[1]));
    nr=0; for(int t=0;t<2;t++){ int oa=os[0]>>t&1,ob=os[1]>>t&1,za=xa>>t&1,zb=xb>>t&1; if(oa!=za){ int fr=oa?a:b,to=oa?b:a; rk_[nr]=idx[t*L+fr]; rnew[nr++]=t*L+to; } else { if(oa&&(os[0]==3)!=(xa==3)){ rk_[nr]=idx[t*L+a]; rnew[nr++]=t*L+a; } if(ob&&(os[1]==3)!=(xb==3)){ rk_[nr]=idx[t*L+b]; rnew[nr++]=t*L+b; } } }
    na=2*ncs; r=na+nr; auto ns1=[&](int j){return j==a?xa:j==b?xb:(int)st[j];}; int rk2[4]={-9,-9,-9,-9}; for(int q=0;q<nr;q++) rk2[q]=rk_[q];
    for(int c=0;c<ncs;c++){ int n=0,j=csite[c]; Ac[c]=j; Ac[c+ncs]=L+j; const int x0=st[j],x1=ns1(j); float d0[2]={D0[j],D0[L+j]},d1[2]={nD[0][c],nD[1][c]},y0[2]={d0[0]*X[j],d0[1]*X[L+j]},y1[2]={d1[0]*nX[0][c],d1[1]*nX[1][c]}; for(auto&x:T->rB[j]){ const int i=x.first,o3=4*(st[i]==3); for(int t=0;t<2;t++){ const int k=idx[t*L+i]; if(k<0||k==rk2[0]||k==rk2[1]||k==rk2[2]||k==rk2[3]) continue; const float*bb=&T->B[((size_t)(t*L+i)*KB+x.second)*8+o3]; const float b0=bb[x0],b1=bb[x1],same=b1*d1[t]-b0*d0[t],mix=b1*y1[t]-b0*y0[t]; ck[c][n]=k; cu[c][n]=t?mix:same; cv[c][n]=t?same:mix; n++; } } cn[c]=n; acc2(Tt,ck[c],cu[c],cv[c],n,E0+(size_t)c*MM,E0+(size_t)(c+ncs)*MM); }
    for(int q=0;q<nr;q++) cp12(E0+(size_t)(na+q)*MM,Tt+(size_t)rk_[q]*MM);
    for(int q=0;q<nr;q++){ float*rd=Rho+(size_t)q*MM; for(int z=0;z<MM;z+=16) ST(rd+z,_mm512_setzero_ps()); int t=rnew[q]/L,i=rnew[q]%L,cl=(i==a?xa:i==b?xb:st[i])==3,n=0; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; float v=T->B[((size_t)(t*L+i)*KB+d)*8+4*cl+ns1(j)]; if(v==0) continue; int c=-1; for(int e=0;e<ncs;e++) if(csite[e]==j) c=e; float dd=c<0?D0[t*L+j]:nD[t][c],xx=c<0?X[t*L+j]:nX[t][c]; v*=dd; rd[t*L+j]=v; rd[(1-t)*L+j]=v*xx; ri[q][n]=t*L+j; rv[q][n++]=v; ri[q][n]=(1-t)*L+j; rv[q][n++]=v*xx; } rn[q]=n; }
    // S transposed: Sm[c][q] = S[q][c]
    alignas(64) int ac[32]={0}; for(int q=0;q<na;q++) ac[q]=Ac[q]; const __m512i i0=_mm512_load_si512(ac),i1=_mm512_load_si512(ac+16); for(int c=0;c<r;c++){ const float*e=E0+(size_t)c*MM; float*o=Sm+c*32; ST(o,_mm512_i32gather_ps(i0,e,4)); if(na>16) ST(o+16,_mm512_i32gather_ps(i1,e,4)); if(c<na) o[c]+=1; for(int q=0;q<nr;q++) o[na+q]=dot12(Rho+(size_t)q*MM,e); }
    if(wantrow){ double A[4][4],D=1; for(int p=0;p<nr;p++) for(int q=0;q<nr;q++) A[p][q]=Sm[(na+p)*32+na+q]; for(int k=0;k<nr;k++){ int b=k; for(int p=k+1;p<nr;p++) if(fabs(A[p][k])>fabs(A[b][k])) b=p; if(b!=k){ D=-D; for(int q=0;q<nr;q++) std::swap(A[b][q],A[k][q]); } D*=A[k][k]; if(A[k][k]==0) break; for(int p=k+1;p<nr;p++){ double f=A[p][k]/A[k][k]; for(int q=k;q<nr;q++) A[p][q]-=f*A[k][q]; } } rrow=D*exp(dj); }
    double det=inv32(Sm,r); return ratio=det*exp(dj); }
  // one spin turned over at site a (singly occupied)
  double flip(int a){ const int b=a,xa=3-s[a],xb=xa; site[0]=a;site[1]=a;os[0]=s[a];os[1]=s[a];ns_[0]=xa;ns_[1]=xa; int8_t*st=s.data(); ncs=0; csite[ncs++]=a; for(int e=0;e<1;e++) for(auto&x:T->rnb[site[e]]){ bool seen=false; for(int c=0;c<ncs;c++) seen|=csite[c]==x.first; if(!seen) csite[ncs++]=x.first; }
    if(2*ncs+4>RM_||ncs>16){ fprintf(stderr,"range\n"); abort(); }
    double dj=0; const float*t0=T->t0.data(),*tt=T->t.data(); float jl=0; auto tl=[&](){ float x=t0[4*a+st[a]]; for(int c=0;c<ncs;c++){ int i=csite[c]; const float*q=tt+(size_t)i*K*16+4*st[i]; const int*nb=m->nb+i*K; for(int d=0;d<K;d++) x+=q[16*d+st[nb[d]]]; } return x; }; jl-=tl(); st[a]=xa;st[b]=xb; jl+=tl();
    alignas(64) float fv[32]; for(int t=0;t<2;t++) for(int c=0;c<ncs;c++){ int i=csite[c],o=t*L+i; float f=T->h0[o*4+st[i]],g=T->e0[o*4+st[i]]; const float*hh=&T->h[(size_t)o*K*16+4*st[i]],*ee=&T->e[(size_t)o*K*16+4*st[i]]; const int*nb=m->nb+i*K; for(int d=0;d<K;d++){ int u=16*d+st[nb[d]]; f+=hh[u]; g+=ee[u]; } fv[t*16+c]=f; nX[t][c]=g; } st[a]=os[0];st[b]=os[1]; for(int t=0;t<2;t++) _mm512_storeu_ps(nD[t],vexp(LD(fv+16*t)));
    auto quad=[&](const double*W,const std::vector<double>&f,double da,double){ return da*f[a]+.5*da*da*W[(size_t)a*L+a]; }; dj=jl+quad(m->w,fq,q_(xa)-q_(os[0]),q_(xb)-q_(os[1]))+quad(m->u,fs,z_(xa)-z_(os[0]),z_(xb)-z_(os[1]))+quad(m->v,fp,p_(xa)-p_(os[0]),p_(xb)-p_(os[1]));
    { const int t=os[0]==1?0:1; nr=1; rk_[0]=idx[t*L+a]; rnew[0]=(1-t)*L+a; }
    na=2*ncs; r=na+nr; auto ns1=[&](int j){return j==a?xa:j==b?xb:(int)st[j];}; int rk2[4]={-9,-9,-9,-9}; for(int q=0;q<nr;q++) rk2[q]=rk_[q];
    for(int c=0;c<ncs;c++){ int n=0,j=csite[c]; Ac[c]=j; Ac[c+ncs]=L+j; const int x0=st[j],x1=ns1(j); float d0[2]={D0[j],D0[L+j]},d1[2]={nD[0][c],nD[1][c]},y0[2]={d0[0]*X[j],d0[1]*X[L+j]},y1[2]={d1[0]*nX[0][c],d1[1]*nX[1][c]}; for(auto&x:T->rB[j]){ const int i=x.first,o3=4*(st[i]==3); for(int t=0;t<2;t++){ const int k=idx[t*L+i]; if(k<0||k==rk2[0]||k==rk2[1]||k==rk2[2]||k==rk2[3]) continue; const float*bb=&T->B[((size_t)(t*L+i)*KB+x.second)*8+o3]; const float b0=bb[x0],b1=bb[x1],same=b1*d1[t]-b0*d0[t],mix=b1*y1[t]-b0*y0[t]; ck[c][n]=k; cu[c][n]=t?mix:same; cv[c][n]=t?same:mix; n++; } } cn[c]=n; acc2(Tt,ck[c],cu[c],cv[c],n,E0+(size_t)c*MM,E0+(size_t)(c+ncs)*MM); }
    for(int q=0;q<nr;q++) cp12(E0+(size_t)(na+q)*MM,Tt+(size_t)rk_[q]*MM);
    for(int q=0;q<nr;q++){ float*rd=Rho+(size_t)q*MM; for(int z=0;z<MM;z+=16) ST(rd+z,_mm512_setzero_ps()); int t=rnew[q]/L,i=rnew[q]%L,cl=(i==a?xa:i==b?xb:st[i])==3,n=0; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; float v=T->B[((size_t)(t*L+i)*KB+d)*8+4*cl+ns1(j)]; if(v==0) continue; int c=-1; for(int e=0;e<ncs;e++) if(csite[e]==j) c=e; float dd=c<0?D0[t*L+j]:nD[t][c],xx=c<0?X[t*L+j]:nX[t][c]; v*=dd; rd[t*L+j]=v; rd[(1-t)*L+j]=v*xx; ri[q][n]=t*L+j; rv[q][n++]=v; ri[q][n]=(1-t)*L+j; rv[q][n++]=v*xx; } rn[q]=n; }
    // S transposed: Sm[c][q] = S[q][c]
    alignas(64) int ac[32]={0}; for(int q=0;q<na;q++) ac[q]=Ac[q]; const __m512i i0=_mm512_load_si512(ac),i1=_mm512_load_si512(ac+16); for(int c=0;c<r;c++){ const float*e=E0+(size_t)c*MM; float*o=Sm+c*32; ST(o,_mm512_i32gather_ps(i0,e,4)); if(na>16) ST(o+16,_mm512_i32gather_ps(i1,e,4)); if(c<na) o[c]+=1; for(int q=0;q<nr;q++) o[na+q]=dot12(Rho+(size_t)q*MM,e); }
    if(wantrow){ double A[4][4],D=1; for(int p=0;p<nr;p++) for(int q=0;q<nr;q++) A[p][q]=Sm[(na+p)*32+na+q]; for(int k=0;k<nr;k++){ int b=k; for(int p=k+1;p<nr;p++) if(fabs(A[p][k])>fabs(A[b][k])) b=p; if(b!=k){ D=-D; for(int q=0;q<nr;q++) std::swap(A[b][q],A[k][q]); } D*=A[k][k]; if(A[k][k]==0) break; for(int p=k+1;p<nr;p++){ double f=A[p][k]/A[k][k]; for(int q=k;q<nr;q++) A[p][q]-=f*A[k][q]; } } rrow=D*exp(dj); }
    double det=inv32(Sm,r); return ratio=det*exp(dj); }
  void acceptF(){ os[1]=ns_[1]; accept(); }
  double pivmin(){ double m=0; for(int q=0;q<r;q++) for(int p=0;p<r;p++) m=std::max(m,(double)fabs(Sm[p*32+q])); return 1/m; }   // after flip, Sm holds the inverse
  // c0 + c.f at the proposed configuration
  double factor(bool coefs=true){ for(int c=0;c<ncs;c++) acc2s(Bt,ck[c],cu[c],cv[c],cn[c],E1+(size_t)c*SE,E1+(size_t)(c+ncs)*SE); for(int q=0;q<nr;q++) cp12(E1+(size_t)(na+q)*SE,Bt+(size_t)rk_[q]*MM);
    const float*F[RM_]; for(int q=0;q<na;q++) F[q]=Q+(size_t)Ac[q]*MM; for(int q=0;q<nr;q++){ float*f=Fr+(size_t)q*MM; const float*P[128]; for(int z=0;z<rn[q];z++) P[z]=Q+(size_t)ri[q][z]*MM; mm(f,MM,1,rv[q],128,P,rn[q],false,false); F[na+q]=f; }
    alignas(64) float Si[32*32]; for(int q=0;q<r;q++) for(int p=0;p<r;p++) Si[q*32+p]=Sm[p*32+q]; mm(Z,MM,r,Si,32,F,r,false,false);
    for(int i=0;i<LL;i+=16){ V a[5][4]; for(int d=0;d<5;d++) for(int e=0;e<4;e++) a[d][e]=LD(Gl+(size_t)(d*4+e)*SG+i); for(int q=0;q<r;q++){ const float*e=E1+(size_t)q*SE+i,*z=Z+(size_t)q*MM+i; const V z0=LD(z),z1=LD(z+LL); 
#define EN(d) { V x=LU(e+DLT[d]),y=LU(e+LL+DLT[d]); a[d][0]=FM(x,z0,a[d][0]); a[d][1]=FM(x,z1,a[d][1]); a[d][2]=FM(y,z0,a[d][2]); a[d][3]=FM(y,z1,a[d][3]); }
        EN(0) EN(1) EN(2) EN(3) EN(4) } for(int d=0;d<5;d++) for(int e=0;e<4;e++) ST(Gn+(size_t)(d*4+e)*SG+i,a[d][e]); }
    if(!coefs) return 0; int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; setpair(st); csn=contract(Gn); st[site[0]]=os[0];st[site[1]]=os[1]; setpair(st); return c0+csn; }
  static inline void acc2s(const float*T,const int*k,const float*u,const float*v,int n,float*eu,float*ev){ acc2(T,k,u,v,n,eu,ev); }
  void accept(){ // T' = T - (T U) S^-1 (P T)
    alignas(64) static thread_local float Y[96*32],PT[96*32]; for(int k=0;k<N;k++){ const float*t=Tt+(size_t)k*MM; float*y=PT+k*32; for(int q=0;q<na;q++) y[q]=t[Ac[q]]; for(int q=0;q<nr;q++) y[na+q]=dot12(Rho+(size_t)q*MM,t)-(k==rk_[q]); for(int q=r;q<32;q++) y[q]=0; }
    for(int k=0;k<N;k++){ V a=_mm512_setzero_ps(),b=a; for(int p=0;p<r;p++){ V c=SET(PT[k*32+p]); a=FM(c,LD(Sm+p*32),a); b=FM(c,LD(Sm+p*32+16),b); } ST(Y+k*32,a); ST(Y+k*32+16,b); }
    const float*F[RM_]; for(int q=0;q<r;q++) F[q]=E0+(size_t)q*MM; mm(Tt,MM,N,Y,32,F,r,true,true); for(int q=0;q<r;q++) F[q]=E1+(size_t)q*SE; mm(Bt,MM,N,Y,32,F,r,true,true); alignas(64) static thread_local float Et[MM*32]; for(int a=0;a<MM;a++) for(int q=0;q<r;q++) Et[a*32+q]=E0[(size_t)q*MM+a]; for(int q=0;q<r;q++) F[q]=Z+(size_t)q*MM; mm(Q,MM,MM,Et,32,F,r,true,true);
    std::swap(Gl,Gn); cs=csn; lpsi0+=log(fabs(ratio)); if(ratio<0) sg0=-sg0; for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ D0[t*L+csite[c]]=nD[t][c]; X[t*L+csite[c]]=nX[t][c]; }
    for(int q=0;q<nr;q++) idx[at[rk_[q]]]=-1; for(int q=0;q<nr;q++){ at[rk_[q]]=rnew[q]; idx[rnew[q]]=rk_[q]; } for(int e=0;e<2;e++){ int i=site[e]; double a=q_(ns_[e])-q_(os[e]),b=z_(ns_[e])-z_(os[e]),c=p_(ns_[e])-p_(os[e]); for(int j=0;j<L;j++){ fq[j]+=a*m->w[(size_t)i*L+j]; fs[j]+=b*m->u[(size_t)i*L+j]; fp[j]+=c*m->v[(size_t)i*L+j]; } s[i]=ns_[e]; } setpair(s.data()); since++; }
  // local energy, and one neighbour drawn with probability |H_xx' psi'/psi|; w = half the sum of these weights
  double eloc2(Rng&g,int8_t*xn,double&wt){ double E=0,W=0; int bi=-1,bj=0,bt=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<4;d++){ int j=m->nn[4*i+d]; if(j<0||(s[j]>>t&1)) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t)); if(x!=0){ x*=factor()/a; E-=x; double y=fabs(x); W+=y; if(g.u()*W<y){ bi=i;bj=j;bt=t; } } } memcpy(xn,s.data(),L); if(bi>=0){ xn[bi]^=1<<bt; xn[bj]^=1<<bt; } wt=.5*W; return E; }
  double eloc(){ double E=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<4;d++){ int j=m->nn[4*i+d]; if(j<0||(s[j]>>t&1)) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t)); if(x!=0) E-=x*factor()/a; } return E; }
};
extern "C" {
void grun(const Par*mp,const double*coef,double c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*info,int8_t*on,double*ow){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1); tables(); Tab T; T.make(mp,coef);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local FR c; c.init(mp,&T,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); Rng r; memcpy(r.s,rng+4*q,32);
    auto chk=[&](){ double l=c.lpsi0,z=c.cs; c.rebuild(); drift=std::max(drift,std::max(fabs(l-c.lpsi0),fabs(z-c.cs)/fabs(c.c0+c.cs))); };
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; double x; if(r.u()<pex){ int i=r.k(L),j=mp->nn[4*i+r.k(4)]; if(j<0) continue; if(!((c.s[i]==1&&c.s[j]==2)||(c.s[i]==2&&c.s[j]==1))) continue; x=c.propose(i,j,c.s[j],c.s[i]); } else { int k=r.k(c.N),t=c.at[k]/L,i=c.at[k]%L,j=mp->nn[4*i+r.k(4)]; if(j<0||(c.s[j]>>t&1)) continue; x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t)); }
        if(!(r.u()<x*x)) continue; double f=c.factor()/(c.c0+c.cs); if(!(r.u()<f*f)) continue; acc++; c.accept(); if(c.since>=every) chk(); } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,c.s.data(),L); if(ol) ol[(size_t)t*nc+q]=c.lpsi0+log(fabs(c.c0+c.cs)); if(oe&&on) oe[(size_t)t*nc+q]=c.eloc2(r,on+((size_t)t*nc+q)*L,ow[(size_t)t*nc+q]); else if(oe) oe[(size_t)t*nc+q]=c.eloc(); } memcpy(conf+(size_t)q*L,c.s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
}

// adds w * f(x) to h; G in the layout of FR::Gl
// class of the coefficients at a site: its place, or (envmode) the numbers of empty and doubly occupied neighbours
static int envmode=0; extern "C" void setenv_(int k){ envmode=k; }
static inline int envcl(const Par&m,const int8_t*st,int i){ if(!envmode) return m.ycl[i]; int nh=0,nd=0; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(j<0) continue; nh+=st[j]==0; nd+=st[j]==3; } return std::min(nh,2)*3+std::min(nd,2); }
static void scat32(const Par&m,const float*G,const int8_t*st,float w,float*f){ const int ns=5; const double*E=m.eta; for(int i=0;i<LL;i++){ auto g=[&](int d,int e,int k){ return G[(size_t)(d*4+e)*SG+k]; }; const float g0=g(0,0,i),g1=g(0,1,i),g2=g(0,2,i),g3=g(0,3,i),Ei=(float)E[i],ni=g0+g3,zi=g0-g3,xi=Ei*(g2+g1),yi=Ei*(g2-g1); const int si=st[i],ecl=envcl(m,st,i); for(int d=0;d<ns;d++){ const int j=m.nbS[i*ns+d]; if(j<0) continue; const int sj=st[j],bk=m.shS[ns+d]; float*o=f+(size_t)(ecl*m.nsh+m.shS[d])*NTOT; const float h0=g(0,0,j),h1=g(0,1,j),h2=g(0,2,j),h3=g(0,3,j),B0=g(d,0,i),B1=g(d,1,i),B2=g(d,2,i),B3=g(d,3,i),A0=g(bk,0,j),A1=g(bk,1,j),A2=g(bk,2,j),A3=g(bk,3,j);
      const float ej=(float)E[j],nj=h0+h3,zj=h0-h3,xj=ej*(h2+h1),yj=ej*(h2-h1),ee=Ei*ej,p0=A0*B0,p1=A1*B2,p2=A2*B1,p3=A3*B3,q0=A3*B0,q1=A2*B2,q2=A1*B1,q3=A0*B3,os=(float)OS[si][sj]; const int ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj];
      o[ev]+=w*(ni*nj-(p0+p1+p2+p3)); o[7+ev]+=w*(zi*zj-(p0-p1-p2+p3)); o[14+ev]+=w*(xi*xj-ee*(q0+q1+q2+q3)); o[21+ev]+=w*(-yi*yj-ee*(q0-q1-q2+q3)); o[28+as]+=w*(ni*xj-ej*(A1*B0+A0*B2+A3*B1+A2*B3)); o[38+od]+=w*os*(ni*zj-(p0-p1+p2-p3)); o[44+as]+=w*ni; o[54+as]+=w*xi; o[64+od]+=w*os*zi;
      if(d){ int a=si*4+sj,b=FL[si]*4+FL[sj]; o[70+a]+=w*B0; o[86+a]+=w*(B0*g3-g2*B1); o[102+a]+=w*(B0*h3-B2*h1); o[70+b]+=w*B3; o[86+b]+=w*(B3*g0-g1*B2); o[102+b]+=w*(B3*h0-B1*h2); o[118+as]+=w*(B0*B3-B2*B1); } } } }
extern "C" void gfeat(const Par*mp,int n,const int8_t*conf,float*f0,float*fh,double*e0){ const int L=mp->L,P=rk(mp); scipy_openblas_set_num_threads64_(1); tables(); std::vector<double> z(P,0.0); Tab T; T.make(mp,z.data());
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ static thread_local FR c; c.init(mp,&T,z.data(),1.0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); float*f=f0+(size_t)q*P,*h=fh+(size_t)q*P; memset(f,0,4*(size_t)P); memset(h,0,4*(size_t)P); double U=0; for(int i=0;i<L;i++) U+=mp->U*(c.s[i]==3); double E=U; scat32(*mp,c.Gl,c.s.data(),1.f,f); for(int k=0;k<P;k++) h[k]=(float)U*f[k]; std::vector<int8_t> y(c.s);
    for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<4;d++){ int j=mp->nn[4*i+d]; if(j<0||(c.s[j]>>t&1)) continue; double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t)); if(x==0) continue; c.factor(false); y[i]^=1<<t; y[j]^=1<<t; scat32(*mp,c.Gn,y.data(),(float)-x,h); y[i]^=1<<t; y[j]^=1<<t; E-=x; } e0[q]=E; } }

typedef FR Eng;
#else
// Fast ratios for the response state of loc.cpp: psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)), f from the local entries of G = b Phi (R Phi)^-1 R g.
// A move changes R by U K-like terms of rank r (changed columns A: the sites whose field, gate or state changes, both spins; changed rows: moved electrons and
// electrons whose own site changes class):  R' = R + U P,  S = 1 + P Phi W^-1 U,  det W' = det W det S,
//      G' = G + (b Phi W^-1 U) S^-1 P (g - Phi W^-1 R g).           So no step grows with the number of electrons except the update after an accepted move.
#include <cstdio>
#include <cstdlib>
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
  double contract(const double*G,const int8_t*st) const { double z=0; const double*E=m->eta; for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m->nbS[i*ns+d]; if(j<0) continue; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m->shS[ns+d]); const double*c=&cft[(size_t)((m->ycl[i]*m->nsh+m->shS[d])*16+st[i]*4+st[j])*16];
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
    for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; if(j<0) continue; for(int c=0;c<2;c++) for(int a=0;a<2;a++){ double v=0; const double*t=&T[(size_t)(c*L+j)*N]; for(int k=0;k<N;k++) v+=t[k]*Rg[(size_t)k*M+a*L+i]; Gl[4*(i*ns+d)+2*c+a]=v; } }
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
    const int nv=W/8; for(int i=0;i<L;i++){ const V8*f0=(V8*)(f+(size_t)i*32),*f1=(V8*)(f+(size_t)(L+i)*32); for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; if(j<0) continue; const V8*e0=(V8*)(e+(size_t)j*32),*e1=(V8*)(e+(size_t)(L+j)*32); V8 a={},b={},c={},g={}; for(int q=0;q<nv;q++){ a+=e0[q]*f0[q]; b+=e0[q]*f1[q]; c+=e1[q]*f0[q]; g+=e1[q]*f1[q]; } double*o=&Gn[4*(i*ns+d)]; const double*p=&Gl[4*(i*ns+d)]; auto h=[](V8 x){return x[0]+x[1]+x[2]+x[3]+x[4]+x[5]+x[6]+x[7];}; o[0]=p[0]+h(a);o[1]=p[1]+h(b);o[2]=p[2]+h(c);o[3]=p[3]+h(g); } }
    int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; csn=contract(Gn.data(),st); st[site[0]]=os[0];st[site[1]]=os[1]; return c0+csn; }
  void accept(){ // after factor(): T' = T - (T U) S^-1 (P T), the same for b T; Q' = Q - (T U) S^-1 P Q
    static thread_local std::vector<double> Y; Y.resize((size_t)r*N); for(int q=0;q<na;q++) for(int k=0;k<N;k++) Y[(size_t)q*N+k]=Tt[(size_t)k*M+Ac[q]]; for(int q=0;q<nr;q++) for(int k=0;k<N;k++){ double v=0; const double*T=&Tt[(size_t)k*M]; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*T[rhoi[q][z]]; Y[(size_t)(na+q)*N+k]=v; }
    for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<N;j++) std::swap(Y[(size_t)k*N+j],Y[(size_t)piv[k]*N+j]); auto ax=[&](int i,int k,double f){ for(int j=0;j<N;j++) Y[(size_t)i*N+j]-=f*Y[(size_t)k*N+j]; }; for(int i=0;i<r;i++) for(int k=0;k<i;k++) ax(i,k,Si[i*r+k]); for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++) ax(i,k,Si[i*r+k]); double d=1/Si[i*r+i]; for(int j=0;j<N;j++) Y[(size_t)i*N+j]*=d; }
    scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E0.data(),M,1.0,Tt.data(),M); scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E1.data(),M,1.0,Bt.data(),M); scipy_cblas_dgemm64_(101,112,111,M,M,r,-1.0,E0.data(),M,F.data(),M,1.0,Q.data(),M);
    Gl.swap(Gn); cs=csn; lpsi0+=log(fabs(ratio)); if(ratio<0) sg0=-sg0; for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ D0[t*L+csite[c]]=nD[t][c]; X[t*L+csite[c]]=nX[t][c]; }
    for(int q=0;q<nr;q++) idx[at[rk_[q]]]=-1; for(int q=0;q<nr;q++){ at[rk_[q]]=rnew[q]; idx[rnew[q]]=rk_[q]; } for(int e=0;e<2;e++){ int i=site[e]; double a=q_(ns_[e])-q_(os[e]),b=z_(ns_[e])-z_(os[e]),c=p_(ns_[e])-p_(os[e]); for(int j=0;j<L;j++){ fq[j]+=a*m->w[(size_t)i*L+j]; fs[j]+=b*m->u[(size_t)i*L+j]; fp[j]+=c*m->v[(size_t)i*L+j]; } s[i]=ns_[e]; } since++; }
  double eloc(){ double E=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<4;d++){ int j=m->nn[4*i+d]; if(j<0||(s[j]>>t&1)) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t),false); if(x!=0) E-=x*factor()/a; } return E; }
};
extern "C" {
void frun(const Par*mp,const double*coef,double c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*info){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); Rng r; memcpy(r.s,rng+4*q,32);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; double x; if(r.u()<pex){ int i=r.k(L),j=mp->nn[4*i+r.k(4)]; if(j<0) continue; if(!((c.s[i]==1&&c.s[j]==2)||(c.s[i]==2&&c.s[j]==1))) continue; x=c.propose(i,j,c.s[j],c.s[i],true); } else { int k=r.k(c.N),t=c.at[k]/L,i=c.at[k]%L,j=mp->nn[4*i+r.k(4)]; if(j<0||(c.s[j]>>t&1)) continue; x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); }
        if(!(r.u()<x*x)) continue; double f=c.factor()/(c.c0+c.cs); if(!(r.u()<f*f)) continue; acc++; c.accept(); if(c.since>=every){ double l=c.lpsi0,z=c.cs; c.rebuild(); drift=std::max(drift,std::max(fabs(l-c.lpsi0),fabs(z-c.cs)/fabs(c.c0+c.cs))); } } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,c.s.data(),L); if(ol) ol[(size_t)t*nc+q]=c.lpsi0+log(fabs(c.c0+c.cs)); if(oe) oe[(size_t)t*nc+q]=c.eloc(); } memcpy(conf+(size_t)q*L,c.s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
// raw features at x (f0) and the sum over x' of H_xx' psi0(x')/psi0(x) f(x') (fh, diagonal included), e0: local energy of psi0 alone. Same layout as loc.cpp
static void scatter(const Par&m,const double*G,const int8_t*st,double*f){ const int L=m.L,ns=m.ns; const double*E=m.eta; static const int O[9]={0,7,14,21,28,38,44,54,64}; memset(f,0,sizeof(double)*rk(&m)); for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m.nbS[i*ns+d]; if(j<0) continue; const int si=st[i],sj=st[j]; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m.shS[ns+d]); double*o=f+(size_t)(m.ycl[i]*m.nsh+m.shS[d])*NTOT;
      const double nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ej=E[j],ee=E[i]*ej,p0=A[0]*B[0],p1=A[1]*B[2],p2=A[2]*B[1],p3=A[3]*B[3],q0=A[3]*B[0],q1=A[2]*B[2],q2=A[1]*B[1],q3=A[0]*B[3],os=OS[si][sj]; const int ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj];
      o[ev]+=ni*nj-(p0+p1+p2+p3); o[7+ev]+=zi*zj-(p0-p1-p2+p3); o[14+ev]+=xi*xj-ee*(q0+q1+q2+q3); o[21+ev]+=-yi*yj-ee*(q0-q1-q2+q3); o[28+as]+=ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]); o[38+od]+=os*(ni*zj-(p0-p1+p2-p3)); o[44+as]+=ni; o[54+as]+=xi; o[64+od]+=os*zi;
      if(d){ int a=si*4+sj,b=FL[si]*4+FL[sj]; o[70+a]+=B[0]; o[86+a]+=B[0]*g0[3]-g0[2]*B[1]; o[102+a]+=B[0]*h[3]-B[2]*h[1]; o[70+b]+=B[3]; o[86+b]+=B[3]*g0[0]-g0[1]*B[2]; o[102+b]+=B[3]*h[0]-B[1]*h[2]; o[118+as]+=B[0]*B[3]-B[2]*B[1]; } } } (void)O; }
void ffeat(const Par*mp,const double*coef,int n,const int8_t*conf,float*f0,float*fh,double*e0){ const int L=mp->L,P=rk(mp); scipy_openblas_set_num_threads64_(1); tables();
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,1.0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); std::vector<double> f(P),h(P); scatter(*mp,c.Gl.data(),c.s.data(),f.data()); double U=0; for(int i=0;i<L;i++) U+=mp->U*(c.s[i]==3); double E=U; for(int k=0;k<P;k++){ f0[(size_t)q*P+k]=(float)f[k]; h[k]=U*f[k]; } std::vector<int8_t> y(c.s);
    for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<4;d++){ int j=mp->nn[4*i+d]; if(j<0||(c.s[j]>>t&1)) continue; double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); if(x==0) continue; c.factor(); y[i]^=1<<t; y[j]^=1<<t; scatter(*mp,c.Gn.data(),y.data(),f.data()); y[i]^=1<<t; y[j]^=1<<t; E-=x; for(int k=0;k<P;k++) h[k]-=x*f[k]; } e0[q]=E; for(int k=0;k<P;k++) fh[(size_t)q*P+k]=(float)h[k]; } }
}

typedef Fast Eng;
#endif
#include <memory>
struct LHost { Par p; std::vector<double> coef; double c0,alpha,e0;
#ifdef __AVX512F__
  Tab T;
#endif
  std::vector<std::unique_ptr<Eng>> eng; };
extern "C" LHost* lz_new(const Par*p,const double*coef,double c0,double alpha,double e0){ LHost*h=new LHost; h->p=*p; h->coef.assign(coef,coef+rk(p)); h->c0=c0; h->alpha=alpha; h->e0=e0; tables();
#ifdef __AVX512F__
  h->T.make(&h->p,h->coef.data());
#endif
  return h; }
// out (n, 3): log|phi|, phase, E_loc of psi (alpha = 0: psi itself, no local energy).  x: n rows of 2 L occupations, down spins first
extern "C" void lz_logpsi(LHost*h,int64_t n,const int8_t*x,double*out){ scipy_openblas_set_num_threads64_(1); const int L=h->p.L; const int nt=omp_get_max_threads(); if((int)h->eng.size()<nt) h->eng.resize(nt);
#pragma omp parallel for schedule(dynamic,1)
  for(int64_t r=0;r<n;r++){ auto&e=h->eng[omp_get_thread_num()]; if(!e){ e.reset(new Eng);
#ifdef __AVX512F__
      e->init(&h->p,&h->T,h->coef.data(),h->c0);
#else
      e->cc=h->coef.data(); e->init(&h->p,h->coef.data(),h->c0);
#endif
    } Eng&c=*e; const int8_t*q=x+r*2*L; for(int i=0;i<L;i++) c.s[i]=(int8_t)(q[L+i]+2*q[i]); double*o=out+3*r; if(!c.refresh()){ o[0]=-INFINITY; o[1]=0; o[2]=0; continue; }
    const double a=c.c0+c.cs,l=c.lpsi0+log(fabs(a)); int sg=c.sg0*(a<0?-1:1); double E=0;
    if(h->alpha!=0) E=c.eloc();
    const double f=1+h->alpha*(E-h->e0); if(f<0) sg=-sg; o[0]=l+log(fabs(f)); o[1]=sg<0?M_PI:0; o[2]=E; } }
