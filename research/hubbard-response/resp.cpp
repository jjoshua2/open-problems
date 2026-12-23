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
struct Par { int L,N,K,KB,nf,nsh; D U; const int *nn,*nb,*nbB,*shell; const D *Phi,*B,*h0,*h,*w,*u,*v,*t0,*t,*e0,*e,*eta; const D *g,*bPhi; const S_ *gf,*bPf; };  // g: nf x L x L, bPhi: nf x 2L x N
static const int NCH=9, NT[NCH]={7,7,7,7,10,6,10,10,6}, NTOT=70;   // 11 zz xx yy | 1x | 1z | one-body: 1 x z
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
  const int B1=NTOT*m.nsh; if(f) memset(f,0,sizeof(D)*m.nf*B1); D cs=0; static thread_local std::vector<S_> dn,dx,dz,dy,ch; dn.resize(L);dx.resize(L);dz.resize(L);dy.resize(L);ch.resize(9*L);
  static thread_local std::vector<S_> Ef; Ef.assign(E,E+L); for(int a=0;a<N*N;a++) w.Mf[a]=(S_)w.Mi[a];
  for(int F=0;F<m.nf;F++){ const S_*g=m.gf+(size_t)F*L*L; S_*Rg=w.Rg.data(); memset(Rg,0,sizeof(S_)*N*2*L);
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const S_*gg=g+(size_t)w.rs[k*KB+d]*L; const S_ a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; S_*o=Rg+(size_t)k*2*L,*o2=o+L;
#pragma omp simd
        for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o2[j]+=b*gg[j]; } }
    gemm(0,0,2*L,N,N,m.bPf+(size_t)F*2*L*N,N,w.Mf.data(),N,w.bT.data(),N); gemm(0,0,2*L,2*L,N,w.bT.data(),N,Rg,2*L,w.G.data(),2*L); S_*G=w.G.data(),*H=w.Gt.data(); const int M=2*L; for(int a=0;a<M;a+=16) for(int b=0;b<M;b+=16) for(int i=a;i<a+16;i++) for(int j=b;j<b+16;j++) H[j*M+i]=G[i*M+j];
    for(int i=0;i<L;i++){ D uu=G[i*M+i],dd=G[(L+i)*M+L+i],ud=G[i*M+L+i],du=G[(L+i)*M+i]; dn[i]=uu+dd; dz[i]=uu-dd; dx[i]=E[i]*(du+ud); dy[i]=E[i]*(du-ud); }
    const D*cf=coef?coef+(size_t)F*B1:nullptr; D*ff=f?f+(size_t)F*B1:nullptr; static const int O[NCH]={0,7,14,21,28,38,44,54,64};
    for(int i=0;i<L;i++){ const S_*Au=G+i*M,*Ad=G+(L+i)*M,*Bu=H+i*M,*Bd=H+(L+i)*M; // A_bc = G[(i,b),(j,c)], B_da = G[(j,d),(i,a)] = H[(i,a),(j,d)]
      const S_ ei=E[i],ni=dn[i],zi=dz[i],xi=dx[i],yi=dy[i]; S_*c=ch.data(); 
#pragma omp simd
      for(int j=0;j<L;j++){ S_ uu=Au[j],ud=Au[L+j],du=Ad[j],dd=Ad[L+j],Buu=Bu[j],Bdu=Bu[L+j],Bud=Bd[j],Bdd=Bd[L+j],ee=ei*Ef[j]; 
        c[j]=ni*dn[j]-(uu*Buu+ud*Bdu+du*Bud+dd*Bdd); c[L+j]=zi*dz[j]-(uu*Buu-ud*Bdu-du*Bud+dd*Bdd); c[2*L+j]=xi*dx[j]-ee*(dd*Buu+du*Bdu+ud*Bud+uu*Bdd); c[3*L+j]=-yi*dy[j]-ee*(dd*Buu-du*Bdu-ud*Bud+uu*Bdd);
        c[4*L+j]=ni*dx[j]-Ef[j]*(ud*Buu+uu*Bdu+dd*Bud+du*Bdd); c[5*L+j]=ni*dz[j]-(uu*Buu-ud*Bdu+du*Bud-dd*Bdd); c[6*L+j]=ni; c[7*L+j]=xi; c[8*L+j]=zi; }
      const int si=s[i]; const int*sh=m.shell+i*L; for(int j=0;j<L;j++){ const int sj=s[j],h=sh[j]*NTOT,ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj]; const D os=OS[si][sj];
        if(ff){ D*o=ff+h; o[ev]+=c[j]; o[7+ev]+=c[L+j]; o[14+ev]+=c[2*L+j]; o[21+ev]+=c[3*L+j]; o[28+as]+=c[4*L+j]; o[38+od]+=os*c[5*L+j]; o[44+as]+=c[6*L+j]; o[54+as]+=c[7*L+j]; o[64+od]+=os*c[8*L+j]; }
        if(cf){ const D*o=cf+h; cs+=o[ev]*c[j]+o[7+ev]*c[L+j]+o[14+ev]*c[2*L+j]+o[21+ev]*c[3*L+j]+o[28+as]*c[4*L+j]+os*o[38+od]*c[5*L+j]+o[44+as]*c[6*L+j]+o[54+as]*c[7*L+j]+os*o[64+od]*c[8*L+j]; } } } }
  if(csum) *csum=cs; return lj+ld; }
struct Rng{ uint64_t s[4]; uint64_t next(){ auto r=[](uint64_t x,int k){return (x<<k)|(x>>(64-k));}; uint64_t a=r(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45); return a; } D u(){ return (next()>>11)*0x1.0p-53; } int k(int n){ return (int)(u()*n);} };
static void place(const int8_t*s,int L,int*at){ int k=0; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) at[k++]=t*L+i; }
extern "C" {
int rk(const Par*m){ return m->nf*NTOT*m->nsh; }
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
