#include <cstddef>
// Stripe backflow with two spin branches (the form of upstream PR #118, scidis, MIT): sampling, local energies, and the amplitude split
// into branch x {constant, tangent, two-body response channels}. Written from the published Flax model; checked against it in test_jax.py.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef double D; typedef int32_t I;
extern "C" void scipy_cblas_dgemm64_(int,int,int,int64_t,int64_t,int64_t,double,const double*,int64_t,const double*,int64_t,double,double*,int64_t);
extern "C" void scipy_openblas_set_num_threads64_(int);
static inline void gemm(bool ta,bool tb,int m,int n,int k,const D*a,int la,const D*b,int lb,D*c,int lc){ scipy_cblas_dgemm64_(101,ta?112:111,tb?112:111,m,n,k,1.0,a,la,b,lb,0.0,c,lc); }
struct Tab { const D *vn,*vs,*g,*dh,*gate,*sec,*thi,*F; };           // vn,vs,F: L x L (diagonal of vn,vs = 0)
struct Model { I L,N,nball,K; D U,n0; const I *nn,*ball,*shell; Tab p,pp,pm; D eps; const D *G,*B; const D *w; D c0; I nsh; I single; };
// w: 2 x 10 x nsh response weights (B: hole filter, G: particle filter). pp, pm: anchor moved by +-eps along the tangent.
struct Conf { std::vector<int8_t> n; std::vector<I> pos[2]; };        // n: 2 L occupations; pos: electron -> site
struct Field { std::vector<D> q[2], bank[2]; D logj; };
struct Work { std::vector<D> den,mag,ed[2],T[2],LF,M,tmp,inv; std::vector<D> ch,mo; Field f; std::vector<D> S[8]; };

static void fields(const Model&m,const Tab&t,const Conf&c,Work&w,D*bank[2],D&logj){
  const int L=m.L,N=m.N; const int8_t*u=c.n.data(),*d=u+L; const I*nn=m.nn;
  static thread_local std::vector<D> q,s,den,mag,ch,mo; static thread_local std::vector<int> nd,nh,dd,hh;
  for(auto*v:{&q,&s,&den,&mag,&ch,&mo}) v->resize(L); for(auto*v:{&nd,&nh,&dd,&hh}) v->resize(L);
  for(int i=0;i<L;i++){ q[i]=u[i]+d[i]-m.n0; s[i]=u[i]-d[i]; dd[i]=u[i]&d[i]; hh[i]=(1-u[i])*(1-d[i]); }
  std::fill(den.begin(),den.end(),0); std::fill(mag.begin(),mag.end(),0);
  for(int j=0;j<L;j++){ const D*a=t.vn+j*L,*b=t.vs+j*L; D x=q[j],y=s[j]; 
#pragma omp simd
    for(int i=0;i<L;i++){ den[i]+=x*a[i]; mag[i]+=y*b[i]; } }
  D gd[7]={0},gh[7]={0}; for(int i=0;i<4;i++){ gd[i+1]=t.dh[i]; gh[i+1]=t.dh[4+i]; }    // index shifted by one: slot 0 = count -1
  const D*Gd=gd+1,*Gh=gh+1; D cost=0,dg=0,lj=0;
  for(int i=0;i<L;i++){ int a=0,b=0; D x=0,y=0; for(int k=0;k<4;k++){ int j=nn[4*i+k]; a+=dd[j]; b+=hh[j]; x+=q[j]; y+=s[j]; } nd[i]=a; nh[i]=b; ch[i]=x; mo[i]=y; }
  for(int i=0;i<L;i++){ cost+=dd[i]*Gd[nh[i]]+hh[i]*Gh[nd[i]]; dg+=dd[i]; lj+=q[i]*den[i]+s[i]*mag[i]; }
  D g=t.g[0]; logj=0.5*lj-g*dg-cost;
  auto addd=[&](int i){return hh[i]*(Gh[nd[i]+1]-Gh[nd[i]]);}; auto deld=[&](int i){return hh[i]*(Gh[nd[i]-1]-Gh[nd[i]]);};
  auto addh=[&](int i){return dd[i]*(Gd[nh[i]+1]-Gd[nh[i]]);}; auto delh=[&](int i){return dd[i]*(Gd[nh[i]-1]-Gd[nh[i]]);};
  static thread_local std::vector<D> rem,ins; rem.resize(L); ins.resize(L);
  for(int i=0;i<L;i++){ D o=dd[i]*Gd[nh[i]]+hh[i]*Gh[nd[i]],a=0,b=0; for(int k=0;k<4;k++){ int j=nn[4*i+k]; a+=dd[i]?deld(j):addh(j); b+=hh[i]?delh(j):addd(j); } rem[i]=a-o; ins[i]=b-o; }
  auto change=[&](int i,int j){ D l=rem[i]-(dd[i]?deld(j):addh(j)), r=ins[j]-(hh[j]?delh(i):addd(i)); return l+r+(1-dd[i])*Gh[nd[i]+1-hh[j]]+(1-hh[j])*Gd[nh[j]+1-dd[i]]; };
  static thread_local std::vector<D> e,W2,W3; e.resize(L); W2.resize(4*L); W3.resize(4*L);
  for(int sp=0;sp<2;sp++){ const int8_t*y=sp?d:u,*o=sp?u:d; D sg=1-2*sp; D*bk=bank[sp]; std::memset(bk,0,sizeof(D)*N*L);
    for(int i=0;i<L;i++) e[i]=std::exp(den[i]+sg*mag[i]-g*o[i]);
    for(int r=0;r<L;r++){ int a=2*y[r]+o[r]; D ie=1/e[r]; for(int k=0;k<4;k++){ int tt=nn[4*r+k]; int b=2*y[tt]+o[tt]; const D*h=t.sec+(a*4+b)*5,*h3=t.thi+(a*4+b)*5; D x1=ch[r]-q[tt],x2=ch[tt]-q[r],x3=sg*(mo[r]-s[tt]),x4=sg*(mo[tt]-s[r]),tr=e[tt]*ie;
        W2[4*r+k]=(h[0]+h[1]*x1+h[2]*x2+h[3]*x3+h[4]*x4)*tr; W3[4*r+k]=(h3[0]+h3[1]*x1+h3[2]*x2+h3[3]*x3+h3[4]*x4)*tr; } }
    for(int k0=0;k0<N;k0++){ int i=c.pos[sp][k0]; D*b=bk+k0*L; D fst[5]; int st[5]; fst[0]=1; st[0]=i;
      for(int k=0;k<4;k++){ int j=nn[4*i+k]; st[k+1]=j; if(y[j]){ fst[k+1]=0; continue; }
        D del=den[j]-den[i]+sg*(mag[j]-mag[i])-t.vn[i*L+j]-t.vs[i*L+j]-g*(o[j]-o[i])-change(i,j); const D*h=t.gate+(o[i]*2+o[j])*5;
        fst[k+1]=(h[0]+h[1]*(ch[i]-q[j])+h[2]*(ch[j]-q[i])+sg*(h[3]*(mo[i]-s[j])+h[4]*(mo[j]-s[i])))*std::exp(del); }
      for(int k=0;k<5;k++) b[st[k]]+=fst[k];
      D v1[25]; int s1[25]; int n1=0; for(int k=0;k<5;k++) if(fst[k]!=0) for(int l=0;l<4;l++){ s1[n1]=nn[4*st[k]+l]; v1[n1++]=fst[k]*W2[4*st[k]+l]; } for(int k=0;k<n1;k++) b[s1[k]]+=v1[k];
      // third layer acts on the updated row; its support is the ball of radius two
      const I*bl=m.ball+i*m.nball; static thread_local std::vector<D> cp; cp.resize(m.nball); for(int k=0;k<m.nball;k++) cp[k]=b[bl[k]];
      for(int k=0;k<m.nball;k++) if(cp[k]!=0){ int r=bl[k]; for(int l=0;l<4;l++) b[nn[4*r+l]]+=cp[k]*W3[4*r+l]; }
    } } }

static D lu(D*a,int n,int*piv){  // row-major LU with partial pivoting; returns sign, det in log via caller
  D s=1; for(int k=0;k<n;k++){ int p=k; D mx=std::fabs(a[k*n+k]); for(int i=k+1;i<n;i++){ D v=std::fabs(a[i*n+k]); if(v>mx){mx=v;p=i;} } piv[k]=p; if(p!=k){ s=-s; for(int j=0;j<n;j++) std::swap(a[k*n+j],a[p*n+j]); }
    D ip=1/a[k*n+k]; for(int i=k+1;i<n;i++){ D f=a[i*n+k]*=ip; if(f==0) continue; D*r=a+i*n,*q=a+k*n; 
#pragma omp simd
      for(int j=k+1;j<n;j++) r[j]-=f*q[j]; } } return s; }
static void logdet(const D*a,int n,D s,D&l,D&sg){ l=0; for(int i=0;i<n;i++){ D v=a[i*n+i]; l+=std::log(std::fabs(v)); if(v<0) s=-s; } sg=s; }

// bank rows are sparse (ball of radius 3): M_A = l F r^T, M_B = l F^T r^T
struct Eval { D logj; D l[2],s[2]; };          // branch log|det| and sign
struct Buf { std::vector<D> b0,b1,LF,LFt,M; std::vector<int> piv; void init(int L,int N){ b0.resize(N*L); b1.resize(N*L); LF.resize(N*L); LFt.resize(N*L); M.resize(N*N); piv.resize(N);} };
static void lfr(const Model&m,const Conf&c,const D*F,bool tr,const D*l,const D*r,Buf&b){  // M (N x N)
  const int L=m.L,N=m.N,nb=m.nball; D*t=b.LFt.data(); // t: L x N = (l F)^T
  std::memset(t,0,sizeof(D)*L*N);
  D*lf=b.LF.data(); std::memset(lf,0,sizeof(D)*N*L);
  for(int k=0;k<N;k++){ const I*bl=m.ball+c.pos[0][k]*nb; D*o=lf+k*L; for(int a=0;a<nb;a++){ D v=l[k*L+bl[a]]; if(v==0) continue; const D*f=F+bl[a]*L; 
#pragma omp simd
      for(int j=0;j<L;j++) o[j]+=v*f[j]; } }
  for(int k=0;k<N;k++) for(int j=0;j<L;j++) t[j*N+k]=lf[k*L+j];
  D*M=b.M.data(); std::memset(M,0,sizeof(D)*N*N); // M^T rows: down electron
  for(int k=0;k<N;k++){ const I*bl=m.ball+c.pos[1][k]*nb; D*o=M+k*N; for(int a=0;a<nb;a++){ D v=r[k*L+bl[a]]; if(v==0) continue; const D*f=t+bl[a]*N; 
#pragma omp simd
      for(int j=0;j<N;j++) o[j]+=v*f[j]; } } }
static Eval anchor(const Model&m,const Tab&t,const D*Ft,const Conf&c,Buf&b,Work&w){
  Eval e; D*bk[2]={b.b0.data(),b.b1.data()}; fields(m,t,c,w,bk,e.logj); 
  for(int k=0;k<2;k++){ if(k==1&&m.single){ e.l[1]=-1e300; e.s[1]=1; break; } lfr(m,c,k?Ft:t.F,false,bk[0],bk[1],b); D s=lu(b.M.data(),m.N,b.piv.data()); logdet(b.M.data(),m.N,s,e.l[k],e.s[k]); } return e; }

static void inverse(D*a,int n,D*inv,D&l,D&s){ std::vector<int> p(n); D sg=lu(a,n,p.data()); logdet(a,n,sg,l,s); std::memset(inv,0,sizeof(D)*n*n); for(int i=0;i<n;i++) inv[i*n+i]=1; for(int k=0;k<n;k++) if(p[k]!=k) for(int j=0;j<n;j++) std::swap(inv[k*n+j],inv[p[k]*n+j]);
  for(int i=0;i<n;i++) for(int k=0;k<i;k++){ D f=a[i*n+k]; for(int j=0;j<n;j++) inv[i*n+j]-=f*inv[k*n+j]; }
  for(int i=n-1;i>=0;i--){ for(int k=i+1;k<n;k++){ D f=a[i*n+k]; for(int j=0;j<n;j++) inv[i*n+j]-=f*inv[k*n+j]; } D f=1/a[i*n+i]; for(int j=0;j<n;j++) inv[i*n+j]*=f; } }

struct Pre { std::vector<D> Ft,Fpt,Fmt,BF,BFB,BFt,BFBt,FBt,FtBt; };   // filtered copies
static void prepare(const Model&m,Pre&p){ const int L=m.L; auto T=[&](const D*F,std::vector<D>&o){ o.resize(L*L); for(int i=0;i<L;i++) for(int j=0;j<L;j++) o[i*L+j]=F[j*L+i]; };
  T(m.p.F,p.Ft); if(m.K){ T(m.pp.F,p.Fpt); T(m.pm.F,p.Fmt); for(auto*v:{&p.BF,&p.BFB,&p.BFt,&p.BFBt,&p.FBt,&p.FtBt}) v->resize(L*L);
    gemm(0,0,L,L,L,m.B,L,m.p.F,L,p.BF.data(),L); gemm(0,1,L,L,L,m.p.F,L,m.B,L,p.FBt.data(),L); gemm(0,1,L,L,L,p.BF.data(),L,m.B,L,p.BFB.data(),L);
    gemm(0,0,L,L,L,m.B,L,p.Ft.data(),L,p.BFt.data(),L); gemm(0,1,L,L,L,p.Ft.data(),L,m.B,L,p.FtBt.data(),L); gemm(0,1,L,L,L,p.BFt.data(),L,m.B,L,p.BFBt.data(),L); } }
// the shell sums of every channel: X[k][h][shell] for one branch. l,r: banks of the electrons that play 'up' and 'down'; magnetisation is passed with its sign
static void response(const Model&m,const D*l,const D*r,const D*F,const D*BF,const D*FBt,const D*BFB,const Conf&c,D sgn,D*X,D&ld,D&sd){
  const int L=m.L,N=m.N; static thread_local std::vector<D> lf,M,Mi,p,q,a,b,u,v,ip,w,A,C_,z; for(auto*x:{&lf,&p,&q,&a,&b,&u,&v,&ip}) x->resize(N*L); for(auto*x:{&M,&Mi}) x->resize(N*N); for(auto*x:{&w,&A,&C_,&z}) x->resize(L*L);
  gemm(0,0,N,L,L,l,L,F,L,lf.data(),L); gemm(0,1,N,N,L,lf.data(),L,r,L,M.data(),N); inverse(M.data(),N,Mi.data(),ld,sd);
  static thread_local std::vector<D> den,mag,dou,hol; for(auto*x:{&den,&mag,&dou,&hol}) x->resize(L); const int8_t*nu=c.n.data(),*nd=nu+L; for(int i=0;i<L;i++){ den[i]=nu[i]+nd[i]-m.n0; mag[i]=sgn*(nu[i]-nd[i]); dou[i]=nu[i]*nd[i]; hol[i]=(1-nu[i])*(1-nd[i]); }
  std::memset(X,0,sizeof(D)*2*10*m.nsh);
  for(int k=0;k<2;k++){ const D*P=l,*Q=r,*bfb=F; if(k){ gemm(0,0,N,L,L,l,L,m.G,L,p.data(),L); gemm(0,0,N,L,L,r,L,m.G,L,q.data(),L); P=p.data(); Q=q.data(); bfb=BFB; }
    gemm(0,1,L,N,L,k?BF:F,L,r,L,a.data(),N); const D*bb=lf.data(); if(k){ gemm(0,0,N,L,L,l,L,FBt,L,b.data(),L); bb=b.data(); }
    gemm(0,0,L,N,N,a.data(),N,Mi.data(),N,u.data(),N); gemm(0,0,N,L,N,Mi.data(),N,bb,L,v.data(),L); gemm(0,0,N,L,N,Mi.data(),N,P,L,ip.data(),L); gemm(1,0,L,L,N,ip.data(),L,Q,L,w.data(),L);
    gemm(0,0,L,L,N,u.data(),N,P,L,A.data(),L); gemm(1,0,L,L,N,v.data(),L,Q,L,C_.data(),L); gemm(0,0,L,L,N,u.data(),N,bb,L,z.data(),L); for(int i=0;i<L*L;i++) z[i]=bfb[i]-z[i];
    D*x=X+k*10*m.nsh; const int n=m.nsh; const D*a_=A.data(),*c_=C_.data(),*w_=w.data(),*z_=z.data();
    for(int i=0;i<L;i++) for(int j=0;j<L;j++){ int s=m.shell[i*L+j]; D li=a_[i*L+i],rj=c_[j*L+j],lj=a_[j*L+j],ri=c_[i*L+i]; D pair=li*rj+w_[i*L+j]*z_[i*L+j], ex=a_[j*L+i]*c_[i*L+j]+w_[i*L+j]*z_[j*L+i], sm=li*lj+ri*rj-a_[i*L+j]*a_[j*L+i]-c_[i*L+j]*c_[j*L+i];
      x[s]+=pair; x[n+s]+=ex; x[2*n+s]+=sm; x[3*n+s]+=(li+ri)*den[j]; x[4*n+s]+=(li-ri)*mag[j]; x[5*n+s]+=(dou[i]+dou[j])*pair; x[6*n+s]+=(hol[i]+hol[j])*pair; x[7*n+s]+=(mag[i]-mag[j])*pair; x[8*n+s]+=(dou[i]*hol[j]+hol[i]*dou[j])*pair; x[9*n+s]+=mag[i]*mag[j]*pair; } } }
// basis values relative to exp(ref): order branch x (const, tangent, 20 channels contracted with w)  -> 44 numbers
static void basis(const Model&m,const Pre&p,const Conf&c,Buf&b,Work&w,D&logj,D ld[2],D sd[2],D*o){
  D*bk[2]={b.b0.data(),b.b1.data()}; Eval ep,em; ep=anchor(m,m.pp,p.Fpt.data(),c,b,w); em=anchor(m,m.pm,p.Fmt.data(),c,b,w); fields(m,m.p,c,w,bk,logj); static thread_local std::vector<D> X; X.resize(2*10*m.nsh);
  for(int k=0;k<2;k++){ if(k==0) response(m,bk[0],bk[1],m.p.F,p.BF.data(),p.FBt.data(),p.BFB.data(),c,1,X.data(),ld[0],sd[0]); else response(m,bk[1],bk[0],m.p.F,p.BF.data(),p.FBt.data(),p.BFB.data(),c,-1,X.data(),ld[1],sd[1]);
    D*y=o+k*22; y[0]=1; y[1]=((ep.l[k]+ep.logj)-(em.l[k]+em.logj))/(2*m.eps); for(int h=0;h<20;h++){ D s=0; for(int j=0;j<m.nsh;j++) s+=X[h*m.nsh+j]*m.w[h*m.nsh+j]; y[2+h]=s; } } }


// ---- reverse pass: d log|A + B| + logj with respect to every number in the tables; F through class labels -------------------------------
struct Grad { D vn[256],vs[256],g,dh[8],gate[20],sec[80],thi[80]; std::vector<D> W; };
static void nbcount(const Conf&c,const I*nn,int L,int i,int&d,int&h){ const int8_t*u=c.n.data(),*v=u+L; d=h=0; for(int k=0;k<4;k++){ int j=nn[4*i+k]; d+=u[j]&v[j]; h+=(1-u[j])*(1-v[j]); } }
static void invsm(const D*M,int n,D*inv,D&l,D&s){ static thread_local std::vector<D> a; a.assign(M,M+n*n); inverse(a.data(),n,inv,l,s); }
static void gradient(const Model&m,const Pre&pr,const Conf&c0,Grad&R,D&lpsi){
  const int L=m.L,N=m.N; const I*nn=m.nn; const Tab&t=m.p; Conf c=c0; const int8_t*u=c.n.data(),*d=u+L; const int nb=m.nsh;
  std::vector<D> q(L),s(L),den(L),mag(L),ch(L),mo(L); 
  for(int i=0;i<L;i++){ q[i]=u[i]+d[i]-m.n0; s[i]=u[i]-d[i]; }
  for(int j=0;j<L;j++) for(int i=0;i<L;i++){ den[i]+=t.vn[j*L+i]*q[j]; mag[i]+=t.vs[j*L+i]*s[j]; }
  for(int i=0;i<L;i++) for(int k=0;k<4;k++){ ch[i]+=q[nn[4*i+k]]; mo[i]+=s[nn[4*i+k]]; }
  auto cnt=[&](D*o,D w,const std::vector<int>&S){ for(int i:S){ int dd=u[i]&d[i],hh=(1-u[i])*(1-d[i]); if(!dd&&!hh) continue; int a,b; nbcount(c,nn,L,i,a,b); if(dd&&b<4) o[b]+=w; if(hh&&a<4) o[4+a]+=w; } };
  std::memset(&R,0,offsetof(Grad,W)); R.W.assign(L*L,0); std::vector<int> all(L); for(int i=0;i<L;i++) all[i]=i; cnt(R.dh,-1,all); D g=t.g[0]; for(int i=0;i<L;i++) R.g-=u[i]*d[i];
  std::vector<D> gden(L),gmag(L); for(int i=0;i<L;i++){ gden[i]=0.5*q[i]; gmag[i]=0.5*s[i]; }
  // logj = 1/2 q vn q + ...: the derivative with respect to vn_ij is 1/2 q_i q_j, collected below through gden_i q_j
  std::vector<D> b1[2],b2[2],b3[2],T2[2],T3[2]; struct H{int k,i,j;D v;D K[8];}; std::vector<H> hop[2]; D lj=0; for(int i=0;i<L;i++) lj+=0.5*(q[i]*den[i]+s[i]*mag[i]); { D x[8]={0}; cnt(x,1,all); for(int k=0;k<8;k++) lj-=x[k]*t.dh[k]; for(int i=0;i<L;i++) lj-=g*u[i]*d[i]; }
  for(int sp=0;sp<2;sp++){ const int8_t*y=sp?d:u,*o=sp?u:d; D sg=1-2*sp; for(auto*b:{&b1[sp],&b2[sp],&b3[sp]}) b->assign(N*L,0); T2[sp].resize(4*L); T3[sp].resize(4*L);
    for(int k=0;k<N;k++){ int i=c.pos[sp][k]; b1[sp][k*L+i]=1; for(int a=0;a<4;a++){ int j=nn[4*i+a]; if(y[j]) continue; H h; h.k=k;h.i=i;h.j=j; std::memset(h.K,0,sizeof h.K); std::vector<int> S={i,j}; for(int e=0;e<4;e++){ S.push_back(nn[4*i+e]); S.push_back(nn[4*j+e]); } std::sort(S.begin(),S.end()); S.erase(std::unique(S.begin(),S.end()),S.end());
          cnt(h.K,-1,S); int8_t*yy=c.n.data()+sp*L; yy[i]=0;yy[j]=1; cnt(h.K,1,S); yy[i]=1;yy[j]=0; D chg=0; for(int e=0;e<8;e++) chg+=h.K[e]*t.dh[e];
          D del=den[j]-den[i]+sg*(mag[j]-mag[i])-t.vn[i*L+j]-t.vs[i*L+j]-g*(o[j]-o[i])-chg; const D*G=t.gate+(o[i]*2+o[j])*5; h.v=std::exp(del); D w=(G[0]+G[1]*(ch[i]-q[j])+G[2]*(ch[j]-q[i])+sg*(G[3]*(mo[i]-s[j])+G[4]*(mo[j]-s[i])))*h.v; b1[sp][k*L+j]+=w; hop[sp].push_back(h); } }
    for(int r=0;r<L;r++) for(int k=0;k<4;k++){ int tt=nn[4*r+k]; const int cl=((2*y[r]+o[r])*4+2*y[tt]+o[tt])*5; const D*h=t.sec+cl,*h3=t.thi+cl; D x[5]={1,ch[r]-q[tt],ch[tt]-q[r],sg*(mo[r]-s[tt]),sg*(mo[tt]-s[r])},tr=std::exp(den[tt]+sg*mag[tt]-g*o[tt]-den[r]-sg*mag[r]+g*o[r]); D a=0,b=0; for(int e=0;e<5;e++){ a+=h[e]*x[e]; b+=h3[e]*x[e]; } T2[sp][4*r+k]=a*tr; T3[sp][4*r+k]=b*tr; }
    b2[sp]=b1[sp]; for(int k=0;k<N;k++) for(int r=0;r<L;r++) if(b1[sp][k*L+r]!=0) for(int a=0;a<4;a++) b2[sp][k*L+nn[4*r+a]]+=b1[sp][k*L+r]*T2[sp][4*r+a];
    b3[sp]=b2[sp]; for(int k=0;k<N;k++) for(int r=0;r<L;r++) if(b2[sp][k*L+r]!=0) for(int a=0;a<4;a++) b3[sp][k*L+nn[4*r+a]]+=b2[sp][k*L+r]*T3[sp][4*r+a]; }
  std::vector<D> lF[2],Fr[2],Mi[2],M(N*N),G[2],tm(N*L); D ld[2]={-1e300,-1e300},sd[2]={1,1}; int nbr=m.single?1:2;
  for(int k=0;k<nbr;k++){ const D*F=k?pr.Ft.data():t.F; lF[k].resize(N*L); Fr[k].resize(N*L); Mi[k].resize(N*N); gemm(0,0,N,L,L,b3[0].data(),L,F,L,lF[k].data(),L); gemm(0,1,N,L,L,b3[1].data(),L,F,L,Fr[k].data(),L); gemm(0,1,N,N,L,lF[k].data(),L,b3[1].data(),L,M.data(),N); invsm(M.data(),N,Mi[k].data(),ld[k],sd[k]); }
  D r=std::max(ld[0],ld[1]),x0=sd[0]*std::exp(ld[0]-r),x1=nbr>1?sd[1]*std::exp(ld[1]-r):0; D wt[2]={x0/(x0+x1),x1/(x0+x1)}; lpsi=lj+r+std::log(std::fabs(x0+x1)); G[0].assign(N*L,0); G[1].assign(N*L,0);
  for(int k=0;k<nbr;k++){ // M = l F r^T (up x down); G_l = M^-T (r F^T), G_r = M^-1 (l F)
    gemm(1,0,N,L,N,Mi[k].data(),N,Fr[k].data(),L,tm.data(),L); for(int a=0;a<N*L;a++) G[0][a]+=wt[k]*tm[a]; gemm(0,0,N,L,N,Mi[k].data(),N,lF[k].data(),L,tm.data(),L); for(int a=0;a<N*L;a++) G[1][a]+=wt[k]*tm[a];
    std::vector<D> X(N*L),W(L*L); gemm(0,0,N,L,N,Mi[k].data(),N,b3[0].data(),L,X.data(),L); gemm(1,0,L,L,N,X.data(),L,b3[1].data(),L,W.data(),L); // W[a,b] = sum l[k,a] Mi[m,k] r[m,b]
    for(int a=0;a<L;a++) for(int b=0;b<L;b++) R.W[k?b*L+a:a*L+b]+=wt[k]*W[a*L+b]; }
  for(int sp=0;sp<2;sp++){ const int8_t*y=sp?d:u,*o=sp?u:d; D sg=1-2*sp; std::vector<D>&A=G[sp]; std::vector<D> gp(L);
    auto layer=[&](const std::vector<D>&bin,const std::vector<D>&T,const D*tab,D*gt){ // A: adjoint of the output, turned into the adjoint of the input
      for(int r=0;r<L;r++) for(int k=0;k<4;k++){ int tt=nn[4*r+k]; D a=0; for(int e=0;e<N;e++) a+=bin[e*L+r]*A[e*L+tt]; int cl=((2*y[r]+o[r])*4+2*y[tt]+o[tt])*5; D x[5]={1,ch[r]-q[tt],ch[tt]-q[r],sg*(mo[r]-s[tt]),sg*(mo[tt]-s[r])},tr=std::exp(den[tt]+sg*mag[tt]-g*o[tt]-den[r]-sg*mag[r]+g*o[r]); for(int e=0;e<5;e++) gt[cl+e]+=a*tr*x[e]; D v=a*T[4*r+k]; gp[tt]+=v; gp[r]-=v; }
      std::vector<D> B=A; for(int e=0;e<N;e++) for(int r=0;r<L;r++) for(int k=0;k<4;k++) B[e*L+r]+=A[e*L+nn[4*r+k]]*T[4*r+k]; A.swap(B); };
    layer(b2[sp],T3[sp],t.thi,R.thi); layer(b1[sp],T2[sp],t.sec,R.sec);
    for(int i=0;i<L;i++){ gden[i]+=gp[i]; gmag[i]+=sg*gp[i]; R.g-=gp[i]*o[i]; }
    for(auto&h:hop[sp]){ int i=h.i,j=h.j; D a=A[h.k*L+j]; int cl=(o[i]*2+o[j])*5; D x[5]={1,ch[i]-q[j],ch[j]-q[i],sg*(mo[i]-s[j]),sg*(mo[j]-s[i])}; D w=0; for(int e=0;e<5;e++){ R.gate[cl+e]+=a*h.v*x[e]; w+=t.gate[cl+e]*x[e]; } w*=h.v*a; gden[j]+=w; gden[i]-=w; gmag[j]+=sg*w; gmag[i]-=sg*w; R.vn[m.shell[i*L+j]]-=w; R.vs[m.shell[i*L+j]]-=w; R.g-=w*(o[j]-o[i]); for(int e=0;e<8;e++) R.dh[e]-=w*h.K[e]; } }
  for(int i=0;i<L;i++) for(int j=0;j<L;j++){ int e=m.shell[i*L+j]; R.vn[e]+=gden[i]*q[j]; R.vs[e]+=gmag[i]*s[j]; } }

struct Rng{ uint64_t s[4]; uint64_t next(){ auto r=[](uint64_t x,int k){return (x<<k)|(x>>(64-k));}; uint64_t a=r(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45); return a; } D u(){ return (next()>>11)*0x1.0p-53; } int k(int n){ return (int)(u()*n);} };
static void load(const Model&m,const int8_t*x,Conf&c){ c.n.assign(x,x+2*m.L); for(int s=0;s<2;s++){ c.pos[s].clear(); for(int i=0;i<m.L;i++) if(x[s*m.L+i]) c.pos[s].push_back(i); } }
static D total(const Eval&e,D&sg){ D r=std::max(e.l[0],e.l[1]); D v=e.s[0]*std::exp(e.l[0]-r)+e.s[1]*std::exp(e.l[1]-r); sg=v<0?-1:1; return r+std::log(std::fabs(v))+e.logj; }

extern "C" {
// Metropolis on |anchor|^2 (sum of branches, or one branch if m.single). oc: ns x nc x 2L, oe: energies of the anchor if eloc
void srun(const Model*mp,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,D pex,int8_t*oc,D*oe,D*ol,D*info){
  const Model&m=*mp; const int L=m.L,N=m.N; Pre p; prepare(m,p); D acc=0,prop=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop)
  for(int q=0;q<nc;q++){ Conf c; load(m,conf+q*2*L,c); Rng r; std::memcpy(r.s,rng+4*q,32); Buf b; b.init(L,N); Work w; D sg; D cur=total(anchor(m,m.p,p.Ft.data(),c,b,w),sg);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; if(r.u()<pex){ int i=r.k(L),j=m.nn[4*i+r.k(4)]; int8_t*u=c.n.data(),*d=u+L; if(!(u[i]!=d[i]&&u[j]!=d[j]&&u[i]!=u[j])) continue; int a=u[i]?i:j,e=u[i]?j:i; int ku=0,kd=0; while(c.pos[0][ku]!=a) ku++; while(c.pos[1][kd]!=e) kd++;
            u[a]=0;u[e]=1;d[e]=0;d[a]=1; c.pos[0][ku]=e; c.pos[1][kd]=a; D s2,n=total(anchor(m,m.p,p.Ft.data(),c,b,w),s2); if(n==n&&std::log(r.u()+1e-300)<2*(n-cur)){cur=n;sg=s2;acc++;} else { u[a]=1;u[e]=0;d[e]=1;d[a]=0; c.pos[0][ku]=a; c.pos[1][kd]=e; } }
          else { int s=r.k(2),k=r.k(N),i=c.pos[s][k],j=m.nn[4*i+r.k(4)]; int8_t*n=c.n.data()+s*L; if(n[j]) continue; n[i]=0;n[j]=1;c.pos[s][k]=j; D s2,v=total(anchor(m,m.p,p.Ft.data(),c,b,w),s2); if(v==v&&std::log(r.u()+1e-300)<2*(v-cur)){cur=v;sg=s2;acc++;} else { n[i]=1;n[j]=0;c.pos[s][k]=i; } } } };
    for(int i=0;i<burn;i++) sweep();
    for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) std::memcpy(oc+((size_t)t*nc+q)*2*L,c.n.data(),2*L); if(ol) ol[(size_t)t*nc+q]=cur;
      if(oe){ D E=0; for(int i=0;i<L;i++) E+=m.U*c.n[i]*c.n[L+i]; load(m,std::vector<int8_t>(c.n).data(),c); D s0,l0=total(anchor(m,m.p,p.Ft.data(),c,b,w),s0); sg=s0;
        for(int s=0;s<2;s++) for(int k=0;k<N;k++){ int i=c.pos[s][k]; int8_t*n=c.n.data()+s*L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(n[j]) continue; n[i]=0;n[j]=1;c.pos[s][k]=j; D s1,l1=total(anchor(m,m.p,p.Ft.data(),c,b,w),s1); E-=s0*s1*std::exp(l1-l0); n[i]=1;n[j]=0;c.pos[s][k]=i; } }
        oe[(size_t)t*nc+q]=E; } }
    std::memcpy(conf+q*2*L,c.n.data(),2*L); std::memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; }
// phi (n x 44): basis functions divided by exp(l_ref), hphi: H applied to them, in the same unit; lref returned
void sbasis(const Model*mp,int n,const int8_t*conf,D*phi,D*hphi,D*lref){
  const Model&m=*mp; const int L=m.L,N=m.N,K=44; Pre p; prepare(m,p); scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ Conf c; load(m,conf+(size_t)q*2*L,c); Buf b; b.init(L,N); Work w; D lj,ld[2],sd[2],o[44]; D*f=phi+(size_t)q*K; basis(m,p,c,b,w,lj,ld,sd,o); D r=std::max(ld[0],ld[1])+lj; lref[q]=r;
    auto val=[&](D*x){ for(int k=0;k<2;k++){ D v=sd[k]*std::exp(ld[k]+lj-r); for(int a=0;a<22;a++) x[k*22+a]=o[k*22+a]*v; } }; val(f); if(!hphi) continue; D*h=hphi+(size_t)q*K; D E=0; for(int i=0;i<L;i++) E+=m.U*c.n[i]*c.n[L+i]; for(int a=0;a<K;a++) h[a]=E*f[a]; D x[44];
    for(int s=0;s<2;s++) for(int k=0;k<N;k++){ int i=c.pos[s][k]; int8_t*nn=c.n.data()+s*L; for(int d=0;d<4;d++){ int j=m.nn[4*i+d]; if(nn[j]) continue; nn[i]=0;nn[j]=1;c.pos[s][k]=j; basis(m,p,c,b,w,lj,ld,sd,o); val(x); for(int a=0;a<K;a++) h[a]-=x[a]; nn[i]=1;nn[j]=0;c.pos[s][k]=i; } } } }
// O (n x P, float32): vn[nsh-1], vs[nsh-1], g, dh[8], gate[20], sec[80], thi[80], then F contracted with cls (L x L labels, sg signs/weights, nF)
void sgrad(const Model*mp,int n,const int8_t*conf,const I*cls,int nF,float*O,D*lp){ const Model&m=*mp; const int L=m.L; Pre p; prepare(m,p); scipy_openblas_set_num_threads64_(1); const int P=2*(m.nsh-1)+189+nF;
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ Conf c; load(m,conf+(size_t)q*2*L,c); static thread_local Grad R; gradient(m,p,c,R,lp[q]); float*o=O+(size_t)q*P; int k=0; for(int i=0;i<m.nsh-1;i++) o[k++]=R.vn[i]; for(int i=0;i<m.nsh-1;i++) o[k++]=R.vs[i]; o[k++]=R.g; for(int i=0;i<8;i++) o[k++]=R.dh[i]; for(int i=0;i<20;i++) o[k++]=R.gate[i]; for(int i=0;i<80;i++) o[k++]=R.sec[i]; for(int i=0;i<80;i++) o[k++]=R.thi[i];
    std::vector<D> f(nF); for(int i=0;i<L*L;i++) if(cls[i]>=0) f[cls[i]]+=R.W[i]; for(int i=0;i<nF;i++) o[k++]=f[i]; } }
}
