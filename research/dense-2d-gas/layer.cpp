// Fast CPU kernels for the packaged layer states of PRs 158 and 97 (balanced 2D electron gas, square cell).
// psi'(y) = exp[ base(x) + W(x) + F(x) - U(x) + pP*P(x) - |L D(x)|^2/(2 t pQ) + U(y) ],  y = T(x): 8 steps x <- x + D(x)/8.
// Sampling is done in x with weight psi'(T(x))^2 |dT/dx|. Everything is in bohr and hartree.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
#include <omp.h>
#include <immintrin.h>
static inline void ftz(){_mm_setcsr(_mm_getcsr()|0x8040);}
#include <stdint.h>
static inline bool fin(double x){uint64_t u;memcpy(&u,&x,8);return ((u>>52)&0x7ff)!=0x7ff;}
static const double BAD=-1e300;
#define BL(n) scipy_##n##_64_
typedef int64_t I;
extern "C" {
void BL(dgemm)(const char*,const char*,const I*,const I*,const I*,const double*,const double*,const I*,const double*,const I*,const double*,double*,const I*);
void BL(dpotrf)(const char*,const I*,double*,const I*,I*);
void BL(dpotri)(const char*,const I*,double*,const I*,I*);
void BL(dpotrs)(const char*,const I*,const I*,const double*,const I*,double*,const I*,I*);
void BL(dgetrf)(const I*,const I*,double*,const I*,I*,I*);
void BL(dgetri)(const I*,double*,const I*,const I*,double*,const I*,I*);
void scipy_openblas_set_num_threads64_(int);
}
typedef std::vector<double> V;
static void mm(char ta,char tb,I m,I n,I k,const double*a,I lda,const double*b,I ldb,double*c,I ldc,double al=1,double be=0){BL(dgemm)(&ta,&tb,&m,&n,&k,&al,a,&lda,b,&ldb,&be,c,&ldc);}
static const double PI=M_PI;

static const int NC=12, NT=NC*(NC+1)/2; // three-electron block: 6 widths x (same, opposite) spin neighbours
struct Sys { bool tri=false,flat=false;   // flat: all map speeds are zero, so the map is the identity and its work is skipped
  double T3[NC][NC]; double cap=4;  bool fast=false;
  int n,nu,np,d2,ns,prof; double rs,L,t,Lc;
  std::vector<int> pi,pk; std::vector<char> same;
  double cu[2][9], ce[2][8], csh[8], css[8];           // base: u, eta (0 same, 1 opposite), charge and spin shells
  double pP,pQ,sW,pF,cU;                               // layer
  std::vector<std::array<double,2>> korb; bool has0;   // orbitals (same for both spins)
  int nW; double pw[32],cw[32]; V tab; double hT; int nT;                 // any mix of W(p) terms; radial table
  int nm; std::vector<int> ma,mb; V cV,cP,cF1; std::vector<int> shell; int mmax; int nlow; V ctot; // half modes
  double bpw[2][8]={}, bu[NC]={}; bool hasb=false;       // extra backflow: plane-wave shells (same, opposite spin) and bounded neighbour vectors, in units of rs
  double kap, vconst; double ab[6], sb[2][6]; // speeds: 0 same spin, 1 opposite
};
static Sys S;

struct Work {
  V dx,dy,r,tmp,e0,e1,h[3],g3[4]; V fr,f1,f2;
  Work(int np){for(V*p:{&dx,&dy,&r,&tmp,&e0,&e1,&fr,&f1,&f2})p->assign(np,0.);for(auto&v:h)v.assign(np,0.);for(auto&v:g3)v.assign(np,0.);}
};

static void geom(const double*x,Work&w){
  const double L=S.L,iL=1/L; const int*pi=S.pi.data(),*pk=S.pk.data(); double*dx=w.dx.data(),*dy=w.dy.data(),*r=w.r.data();
  #pragma omp simd
  for(int p=0;p<S.np;p++){double a=x[2*pi[p]]-x[2*pk[p]],b=x[2*pi[p]+1]-x[2*pk[p]+1];a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);dx[p]=a;dy[p]=b;r[p]=std::sqrt(a*a+b*b);}
}
// pair displacement e (bohr), its first derivatives h = (xx,xy,yy), second derivatives g3 = (xxx,xxy,xyy,yyy) in bohr
template<int ord> static void field(Work&w){
  const int np=S.np; const double L=S.L,iL=1/L,c=-PI/156;
  double*e0=w.e0.data(),*e1=w.e1.data(),*hx=w.h[0].data(),*hm=w.h[1].data(),*hy=w.h[2].data(),*a3=w.g3[0].data(),*b3=w.g3[1].data(),*c3=w.g3[2].data(),*d3=w.g3[3].data();
  const double*dx=w.dx.data(),*dy=w.dy.data();const char*sm=S.same.data();
  memset(e0,0,8*np);memset(e1,0,8*np);if(ord>0){memset(hx,0,8*np);memset(hm,0,8*np);memset(hy,0,8*np);}if(ord>1)for(auto&v:w.g3)memset(v.data(),0,8*np);
  for(int b=0;b<6;b++){ const double a=S.ab[b],cs0=c*S.sb[0][b],cs1=c*S.sb[1][b];
    #pragma omp simd
    for(int p=0;p<np;p++){
      double cs=sm[p]?cs0:cs1,u=dx[p]*iL,v=dy[p]*iL,u2=u-std::copysign(1.,u),v2=v-std::copysign(1.,v);
      double q0=std::exp(-a*u*u),q1=std::exp(-a*u2*u2),r0=std::exp(-a*v*v),r1=std::exp(-a*v2*v2);
      double Bx=q0+q1,By=r0+r1,Ax=u*q0+u2*q1,Ay=v*r0+v2*r1;
      e0[p]+=cs*Ax*By;e1[p]+=cs*Ay*Bx;
      if(ord>0){double Px=(1-2*a*u*u)*q0+(1-2*a*u2*u2)*q1,Py=(1-2*a*v*v)*r0+(1-2*a*v2*v2)*r1;
        hx[p]+=cs*Px*By;hy[p]+=cs*Py*Bx;hm[p]+=-2*a*cs*Ax*Ay;
        if(ord>1){double Qx=(-6*a*u+4*a*a*u*u*u)*q0+(-6*a*u2+4*a*a*u2*u2*u2)*q1,Qy=(-6*a*v+4*a*a*v*v*v)*r0+(-6*a*v2+4*a*a*v2*v2*v2)*r1;
          a3[p]+=cs*Qx*By;b3[p]+=-2*a*cs*Px*Ay;c3[p]+=-2*a*cs*Ax*Py;d3[p]+=cs*Qy*Bx;}}
    }}
  #pragma omp simd
  for(int p=0;p<np;p++){e0[p]*=L;e1[p]*=L;}
  if(ord>1)for(auto&v:w.g3)for(int p=0;p<np;p++)v[p]*=iL;
}
static void fieldf(Work&w){ // e, h, g3 in single precision
  const int np=S.np;const float iL=1/S.L,c=-PI/156,L=S.L;static thread_local std::vector<float> o;o.assign(9*np,0.f);float*O=o.data();const double*dx=w.dx.data(),*dy=w.dy.data();
  for(int b=0;b<6;b++){const float a=S.ab[b],cs=c*S.sb[0][b]; /* fast mode is unused */
    #pragma omp simd
    for(int p=0;p<np;p++){float u=(float)dx[p]*iL,v=(float)dy[p]*iL,u2=u-std::copysign(1.f,u),v2=v-std::copysign(1.f,v),q0=std::exp(-a*u*u),q1=std::exp(-a*u2*u2),r0=std::exp(-a*v*v),r1=std::exp(-a*v2*v2),Bx=q0+q1,By=r0+r1,Ax=u*q0+u2*q1,Ay=v*r0+v2*r1,
      Px=(1-2*a*u*u)*q0+(1-2*a*u2*u2)*q1,Py=(1-2*a*v*v)*r0+(1-2*a*v2*v2)*r1,Qx=(-6*a*u+4*a*a*u*u*u)*q0+(-6*a*u2+4*a*a*u2*u2*u2)*q1,Qy=(-6*a*v+4*a*a*v*v*v)*r0+(-6*a*v2+4*a*a*v2*v2*v2)*r1;
      O[p]+=cs*Ax*By;O[p+np]+=cs*Ay*Bx;O[p+2*np]+=cs*Px*By;O[p+3*np]-=2*a*cs*Ax*Ay;O[p+4*np]+=cs*Py*Bx;O[p+5*np]+=cs*Qx*By;O[p+6*np]-=2*a*cs*Px*Ay;O[p+7*np]-=2*a*cs*Ax*Py;O[p+8*np]+=cs*Qy*Bx;}}
  double*D[9]={w.e0.data(),w.e1.data(),w.h[0].data(),w.h[1].data(),w.h[2].data(),w.g3[0].data(),w.g3[1].data(),w.g3[2].data(),w.g3[3].data()};float sc[9]={L,L,1,1,1,iL,iL,iL,iL};
  for(int k=0;k<9;k++){double*d=D[k];const float*q=O+k*np,z=sc[k];for(int p=0;p<np;p++)d[p]=z*q[p];}}
static void scat(const double*a,const double*b,double*o){for(int p=0;p<S.np;p++){int i=S.pi[p],k=S.pk[p];o[2*i]+=a[p];o[2*i+1]+=b[p];o[2*k]-=a[p];o[2*k+1]-=b[p];}}
// matrix of a symmetric pair Hessian
static void pairmat(const V*h,double*M,double scale,double diag){int N=S.d2;memset(M,0,8*(size_t)N*N);
  for(int p=0;p<S.np;p++){int i=2*S.pi[p],k=2*S.pk[p];double a=scale*h[0][p],b=scale*h[1][p],c=scale*h[2][p];
    M[i+N*i]+=a;M[i+1+N*i]+=b;M[i+N*(i+1)]+=b;M[i+1+N*(i+1)]+=c;M[k+N*k]+=a;M[k+1+N*k]+=b;M[k+N*(k+1)]+=b;M[k+1+N*(k+1)]+=c;
    M[i+N*k]=M[k+N*i]=-a;M[i+1+N*k]=M[k+N*(i+1)]=-b;M[i+N*(k+1)]=M[k+1+N*i]=-b;M[i+1+N*(k+1)]=M[k+1+N*(i+1)]=-c;}
  for(int i=0;i<N;i++)M[i+N*i]+=diag;}

// regular radial pieces: value, d/dr, d2/dr2
static inline void erfr(double r,double w,double&f,double&f1,double&f2){double g=M_2_SQRTPI/w*std::exp(-r*r/(w*w));f=std::erf(r/w)/r;f1=(g-f)/r;f2=-2*g/(w*w)-2*f1/r;}
static inline void poly(double r,const double*C,int m,double Lc,double&f,double&f1,double&f2){ // (r-Lc)^3 sum C r^l
  if(r>=Lc){f=f1=f2=0;return;} double v=0,d=0,s=0;for(int l=m-1;l>=0;l--){s=s*r+2*d;d=d*r+v;v=v*r+C[l];}
  double q=r-Lc;f=q*q*q*v;f1=3*q*q*v+q*q*q*d;f2=6*q*v+6*q*q*d+q*q*q*s;}
// total radial log factor in x (base u + pP*P(real part) + sum of W terms) and its slope, tabulated for both spin types
static void buildtab(){S.nT=8192;double R=S.L*.7072;S.hT=R/S.nT;S.tab.assign(4*(S.nT+2),0.);const double wt=4*std::sqrt(S.t),wk=1/S.kap;
  for(int i=0;i<=S.nT+1;i++){double r=std::max(i*S.hT,1e-3*S.hT),a,a1,a2,b,b1,b2,f=0,g=0;erfr(r,wt,a,a1,a2);erfr(r,wk,b,b1,b2);f+=-S.t*S.pP*(a-b);g+=-S.t*S.pP*(a1-b1);
    for(int j=0;j<S.nW;j++)if(S.cw[j]!=0){double s=S.pw[j]*S.t,c,c1,c2;erfr(r,4*std::sqrt(s),c,c1,c2);f-=S.cw[j]*s*(c-a);g-=S.cw[j]*s*(c1-a1);}
    for(int k=0;k<2;k++){double u,u1,u2;poly(r,S.cu[k],9,S.Lc,u,u1,u2);S.tab[4*i+2*k]=f+u;S.tab[4*i+2*k+1]=(g+u1)*S.hT;}}}
static void radial(Work&w){const double*T=S.tab.data(),ih=1/S.hT;const char*sm=S.same.data();const double*r=w.r.data();double*f=w.fr.data(),*g=w.f1.data();const int np=S.np;
  #pragma omp simd
  for(int p=0;p<np;p++){double z=r[p]*ih;int64_t i=(int64_t)z;double u=z-i;int64_t o=4*i+(sm[p]?0:2);double a=T[o],b=T[o+1],c=T[o+4],d=T[o+5],e=c-a,q=3*e-2*b-d,h=b+d-2*e;f[p]=a+u*(b+u*(q+u*h));g[p]=(b+u*(2*q+3*u*h))*ih;}}
// raw pair vectors of each width in units of rs: raw[b][k]: 0,1 vector; 2,3,4 first derivative (xx,xy,yy) per bohr; 5..8 second derivative
struct Raw{std::vector<V> a;Raw(int np,int m){a.assign(6*m,V(np));this->m=m;}int m;double*at(int b,int k){return a[b*m+k].data();}};
// three images per axis: with two, the far image switches side at zero separation, a jump of about exp(-.99 n) that matters below 26 electrons
static void rawfield(const Work&w,Raw&R){const double L=S.L,iL=1/L,s0=L/S.rs,s1=1/S.rs,s2=1/(S.rs*L);const double*dx=w.dx.data(),*dy=w.dy.data();const int np=S.np;const bool third=R.m>5;
  for(int b=0;b<6;b++){const double a=S.ab[b];double*o0=R.at(b,0),*o1=R.at(b,1),*o2=R.at(b,2),*o3=R.at(b,3),*o4=R.at(b,4);
    #pragma omp simd
    for(int p=0;p<np;p++){double u=dx[p]*iL,v=dy[p]*iL,u2=u-std::copysign(1.,u),v2=v-std::copysign(1.,v),u3=u+std::copysign(1.,u),v3=v+std::copysign(1.,v),q0=std::exp(-a*u*u),q1=std::exp(-a*u2*u2),r0=std::exp(-a*v*v),r1=std::exp(-a*v2*v2),q2=std::exp(-a*u3*u3),r2=std::exp(-a*v3*v3),Bx=q0+q1+q2,By=r0+r1+r2,Ax=u*q0+u2*q1+u3*q2,Ay=v*r0+v2*r1+v3*r2,Px=(1-2*a*u*u)*q0+(1-2*a*u2*u2)*q1+(1-2*a*u3*u3)*q2,Py=(1-2*a*v*v)*r0+(1-2*a*v2*v2)*r1+(1-2*a*v3*v3)*r2;
      o0[p]=s0*Ax*By;o1[p]=s0*Ay*Bx;o2[p]=s1*Px*By;o3[p]=-2*a*s1*Ax*Ay;o4[p]=s1*Py*Bx;}
    if(third){double*q5=R.at(b,5),*q6=R.at(b,6),*q7=R.at(b,7),*q8=R.at(b,8);
      #pragma omp simd
      for(int p=0;p<np;p++){double u=dx[p]*iL,v=dy[p]*iL,u2=u-std::copysign(1.,u),v2=v-std::copysign(1.,v),u3=u+std::copysign(1.,u),v3=v+std::copysign(1.,v),q0=std::exp(-a*u*u),q1=std::exp(-a*u2*u2),r0=std::exp(-a*v*v),r1=std::exp(-a*v2*v2),q2=std::exp(-a*u3*u3),r2=std::exp(-a*v3*v3),Bx=q0+q1+q2,By=r0+r1+r2,Ax=u*q0+u2*q1+u3*q2,Ay=v*r0+v2*r1+v3*r2,Px=(1-2*a*u*u)*q0+(1-2*a*u2*u2)*q1+(1-2*a*u3*u3)*q2,Py=(1-2*a*v*v)*r0+(1-2*a*v2*v2)*r1+(1-2*a*v3*v3)*r2,Qx=(-6*a*u+4*a*a*u*u*u)*q0+(-6*a*u2+4*a*a*u2*u2*u2)*q1+(-6*a*u3+4*a*a*u3*u3*u3)*q2,Qy=(-6*a*v+4*a*a*v*v*v)*r0+(-6*a*v2+4*a*a*v2*v2*v2)*r1+(-6*a*v3+4*a*a*v3*v3*v3)*r2;
        q5[p]=s2*Qx*By;q6[p]=-2*a*s2*Px*Ay;q7[p]=-2*a*s2*Ax*Py;q8[p]=s2*Qy*Bx;}}}}
static void chanV(Raw&R,V&Vc){const int N=S.d2;Vc.assign(NC*N,0.);for(int b=0;b<6;b++){const double*a=R.at(b,0),*c=R.at(b,1);for(int p=0;p<S.np;p++){double*o=&Vc[(2*b+(S.same[p]?0:1))*N];int i=2*S.pi[p],k=2*S.pk[p];o[i]+=a[p];o[i+1]+=c[p];o[k]-=a[p];o[k+1]-=c[p];}}}
// bounded vectors U = V/sqrt(1+|V|^2/cap)
static void capU(const V&Vc,V&U){U.resize(Vc.size());for(size_t i=0;i<Vc.size();i+=2){double s=1/std::sqrt(1+(Vc[i]*Vc[i]+Vc[i+1]*Vc[i+1])/S.cap);U[i]=s*Vc[i];U[i+1]=s*Vc[i+1];}}
// value sum_{c<=d} T3 U^c.U^d and gradient added to grad
static double three(Raw&R,V&Vc,V&U,V&F){const int N=S.d2;chanV(R,Vc);capU(Vc,U);double val=0;F.assign(NC*N,0.);
  for(int c=0;c<NC;c++)for(int d=c;d<NC;d++){double t=S.T3[c][d];if(t==0)continue;double q=0;const double*a=&U[c*N],*b=&U[d*N];double*fa=&F[c*N],*fb=&F[d*N];for(int i=0;i<N;i++){q+=a[i]*b[i];fa[i]+=t*b[i];fb[i]+=t*a[i];}val+=t*q;}
  return val;}
// gradient by the positions from the forces F on the bounded vectors
static void threeback(Raw&R,const V&Vc,V&F,double*grad){const int N=S.d2;
  for(int c=0;c<NC;c++)for(int i=0;i<N;i+=2){double x=Vc[c*N+i],y=Vc[c*N+i+1],s=1/std::sqrt(1+(x*x+y*y)/S.cap),k=s*s*s/S.cap,a=F[c*N+i],b=F[c*N+i+1],z=k*(x*a+y*b);F[c*N+i]=s*a-z*x;F[c*N+i+1]=s*b-z*y;}
  for(int b=0;b<6;b++){const double*hx=R.at(b,2),*hm=R.at(b,3),*hy=R.at(b,4);for(int p=0;p<S.np;p++){const double*f=&F[(2*b+(S.same[p]?0:1))*N];int i=2*S.pi[p],k=2*S.pk[p];double a=f[i]-f[k],c=f[i+1]-f[k+1],u=hx[p]*a+hm[p]*c,v=hm[p]*a+hy[p]*c;grad[i]+=u;grad[i+1]+=v;grad[k]-=u;grad[k+1]-=v;}}}
// plane-wave backflow: q_i += rs sum_G b_G Ghat sum_j sin(G.(x_i-x_j)), separately for partners of the same and of the opposite spin
struct PW{double C[2],Q[2];};
static void pwadd(const V&co,const V&si,double*q){const int n=S.n,nu=S.nu;const double kk=2*PI/S.L;for(int k=0;k<S.nlow;k++){int sh=S.shell[k];if(sh<0)continue;double b0=S.bpw[0][sh],b1=S.bpw[1][sh];if(b0==0&&b1==0)continue;const double*c=&co[(size_t)k*n],*s=&si[(size_t)k*n];double C[2]={0,0},Q[2]={0,0};for(int i=0;i<n;i++){C[i>=nu]+=c[i];Q[i>=nu]+=s[i];}
    double mx=S.ma[k],my=S.mb[k],f=2*S.rs/std::sqrt(mx*mx+my*my);(void)kk;for(int i=0;i<n;i++){int z=i>=nu;double cc=b0*C[z]+(S.ns==2?b1*C[1-z]:0),qq=b0*Q[z]+(S.ns==2?b1*Q[1-z]:0),v=f*(s[i]*cc-c[i]*qq);q[2*i]+=mx*v;q[2*i+1]+=my*v;}}}
static void pwback(const V&co,const V&si,const double*gq,double*grad){const int n=S.n,nu=S.nu;const double kk=2*PI/S.L;for(int k=0;k<S.nlow;k++){int sh=S.shell[k];if(sh<0)continue;double b0=S.bpw[0][sh],b1=S.bpw[1][sh];if(b0==0&&b1==0)continue;const double*c=&co[(size_t)k*n],*s=&si[(size_t)k*n];double C[2]={0,0},Q[2]={0,0},Fc[2]={0,0},Fs[2]={0,0};double mx=S.ma[k],my=S.mb[k],f=2*S.rs/std::sqrt(mx*mx+my*my);
    for(int i=0;i<n;i++){int z=i>=nu;C[z]+=c[i];Q[z]+=s[i];double F=mx*gq[2*i]+my*gq[2*i+1];Fc[z]+=F*c[i];Fs[z]+=F*s[i];}
    for(int i=0;i<n;i++){int z=i>=nu;double F=mx*gq[2*i]+my*gq[2*i+1],b=S.ns==2?b1:0,cc=b0*C[z]+b*C[1-z],qq=b0*Q[z]+b*Q[1-z],fc=b0*Fc[z]+b*Fc[1-z],fs=b0*Fs[z]+b*Fs[1-z];double v=f*kk*(F*(c[i]*cc+s[i]*qq)-(s[i]*fs+c[i]*fc));grad[2*i]+=mx*v;grad[2*i+1]+=my*v;}}}
struct Modes{V cx,sx,cy,sy,c,s;};
static void phases(const double*x,V&co,V&si,int nm){int n=S.n,M=S.mmax+1;double kk=2*PI/S.L;static thread_local V cx,sx,cy,sy;cx.resize(M*n);sx.resize(M*n);cy.resize(M*n);sy.resize(M*n);
  for(int i=0;i<n;i++){cx[i]=cy[i]=1;sx[i]=sy[i]=0;cx[n+i]=std::cos(kk*x[2*i]);sx[n+i]=std::sin(kk*x[2*i]);cy[n+i]=std::cos(kk*x[2*i+1]);sy[n+i]=std::sin(kk*x[2*i+1]);}
  for(int m=2;m<M;m++){
    #pragma omp simd
    for(int i=0;i<n;i++){cx[m*n+i]=cx[(m-1)*n+i]*cx[n+i]-sx[(m-1)*n+i]*sx[n+i];sx[m*n+i]=sx[(m-1)*n+i]*cx[n+i]+cx[(m-1)*n+i]*sx[n+i];cy[m*n+i]=cy[(m-1)*n+i]*cy[n+i]-sy[(m-1)*n+i]*sy[n+i];sy[m*n+i]=sy[(m-1)*n+i]*cy[n+i]+cy[(m-1)*n+i]*sy[n+i];}}
  co.resize((size_t)nm*n);si.resize((size_t)nm*n);
  for(int k=0;k<nm;k++){int a=S.ma[k],b=abs(S.mb[k]);double g=S.mb[k]<0?-1:1;const double*A=&cx[a*n],*B=&sx[a*n],*C=&cy[b*n],*D=&sy[b*n];double*o=&co[(size_t)k*n],*q=&si[(size_t)k*n];
    #pragma omp simd
    for(int i=0;i<n;i++){o[i]=A[i]*C[i]-g*B[i]*D[i];q[i]=B[i]*C[i]+g*A[i]*D[i];}}}

// determinants with backflow: returns log|det|, gradient wrt orbital coordinates q; optionally inverse data
struct Det{V q,gq,Phi,Inv,Dx[2];double lg;int sign;};
static void etapair(const Work&w,int p,double&e,double&e1,double&e2){poly(w.r[p],S.ce[S.same[p]?0:1],8,S.Lc,e,e1,e2);}
static bool dets(const double*q,Det&D,bool grad){int m=S.nu;I mi=m,info;std::vector<I> piv(m);V wk(m*64);D.lg=0;D.sign=1;D.gq.assign(S.d2,0.);D.Inv.resize(S.ns*m*m);D.Dx[0].resize(S.ns*m*m);D.Dx[1].resize(S.ns*m*m);
  int nk=S.korb.size();
  for(int s=0;s<S.ns;s++){double*A=&D.Inv[s*m*m];double*P=D.Dx[0].data()+s*m*m,*Q=D.Dx[1].data()+s*m*m; // A[j+m*i]=phi_j(q_i) column = electron
    for(int i=0;i<m;i++){const double*z=q+2*(s*m+i);A[m*i]=1;P[m*i]=Q[m*i]=0;for(int j=0;j<nk;j++){double kx=S.korb[j][0],ky=S.korb[j][1],a=kx*z[0]+ky*z[1],c=std::cos(a),d=std::sin(a);A[1+j+m*i]=c;A[1+nk+j+m*i]=d;P[1+j+m*i]=-kx*d;P[1+nk+j+m*i]=kx*c;Q[1+j+m*i]=-ky*d;Q[1+nk+j+m*i]=ky*c;}}
    BL(dgetrf)(&mi,&mi,A,&mi,piv.data(),&info);if(info)return false;
    for(int i=0;i<m;i++){double v=A[i+m*i];if(v<0)D.sign=-D.sign;if(piv[i]!=i+1)D.sign=-D.sign;D.lg+=std::log(std::fabs(v));}
    if(grad){I lw=m*64;BL(dgetri)(&mi,A,&mi,piv.data(),wk.data(),&lw,&info); // A = inverse: Inv[i + m*j] : i electron, j orbital
      for(int i=0;i<m;i++){double a=0,b=0;for(int j=0;j<m;j++){a+=A[i+m*j]*P[j+m*i];b+=A[i+m*j]*Q[j+m*i];}D.gq[2*(s*m+i)]=a;D.gq[2*(s*m+i)+1]=b;}}
  }return true;}

// log of base*amplitude factors at x without U terms and without the Jacobian; gradient optional. extra: add 1/2 tr dD (leading Jacobian)
static double core(const double*x,double*grad,Work&w,Det&D,double jac,double*Dout,bool&ok){
  int N=S.d2,np=S.np;geom(x,w);radial(w);double val=0;for(int p=0;p<np;p++)val+=w.fr[p];
  if(grad){memset(grad,0,8*N);for(int p=0;p<np;p++){double c=w.f1[p]/w.r[p];w.e0[p]=c*w.dx[p];w.e1[p]=c*w.dy[p];}scat(w.e0.data(),w.e1.data(),grad);}
  // Fourier
  static thread_local V co,si;phases(x,co,si,S.nm);int n=S.n,nu=S.nu;double kk=2*PI/S.L;
  for(int k=0;k<S.nm;k++){const double*c=&co[(size_t)k*n],*s=&si[(size_t)k*n];double C=0,Q=0;
    #pragma omp simd reduction(+:C,Q)
    for(int i=0;i<n;i++){C+=c[i];Q+=s[i];}
    double a=S.ctot[k];val+=a*(C*C+Q*Q-n);double kx=kk*S.ma[k],ky=kk*S.mb[k];
    double b=k<S.nlow&&S.shell[k]>=0?S.css[S.shell[k]]:0,Cz=0,Qz=0;if(b!=0){for(int i=0;i<n;i++){double z=i<nu?1:-1;Cz+=z*c[i];Qz+=z*s[i];}val+=b*(Cz*Cz+Qz*Qz-n);}
    if(grad){
      #pragma omp simd
      for(int i=0;i<n;i++){double g=2*a*(-s[i]*C+c[i]*Q);grad[2*i]+=kx*g;grad[2*i+1]+=ky*g;}
      if(b!=0)for(int i=0;i<n;i++){double z=i<nu?1:-1,g=2*b*z*(-s[i]*Cz+c[i]*Qz);grad[2*i]+=kx*g;grad[2*i+1]+=ky*g;}}}
  static thread_local Raw*R=nullptr;static thread_local int Rn=0;static thread_local V Vc,U3,F3;const bool tri=S.tri||S.hasb;if(tri){if(!R||Rn!=S.np){delete R;R=new Raw(S.np,5);Rn=S.np;}rawfield(w,*R);val+=three(*R,Vc,U3,F3);}
  if(S.flat){if(Dout)memset(Dout,0,8*N);}else{
  // displacement cost and Jacobian surrogate
  if(grad){if(S.fast)fieldf(w);else field<2>(w);}else field<1>(w);
  static thread_local V Dv;Dv.assign(N,0.);scat(w.e0.data(),w.e1.data(),Dv.data());double qq=0;for(double v:Dv)qq+=v*v;double cq=-1/(2*S.t*S.pQ);val+=cq*qq;
  if(jac!=0){double tr=0;for(int p=0;p<np;p++)tr+=2*(w.h[0][p]+w.h[2][p]);val+=0.5*jac*tr;}
  if(Dout)memcpy(Dout,Dv.data(),8*N);
  if(grad){for(int p=0;p<np;p++){int i=S.pi[p],k=S.pk[p];double a=2*cq*(Dv[2*i]-Dv[2*k]),b=2*cq*(Dv[2*i+1]-Dv[2*k+1]);w.e0[p]=w.h[0][p]*a+w.h[1][p]*b+jac*(w.g3[0][p]+w.g3[2][p]);w.e1[p]=w.h[1][p]*a+w.h[2][p]*b+jac*(w.g3[1][p]+w.g3[3][p]);}scat(w.e0.data(),w.e1.data(),grad);}
  }
  // backflow + determinants
  D.q.assign(x,x+N);for(int p=0;p<np;p++){double e,e1,e2;etapair(w,p,e,e1,e2);w.f1[p]=e;w.f2[p]=e1;w.e0[p]=e*w.dx[p];w.e1[p]=e*w.dy[p];}
  scat(w.e0.data(),w.e1.data(),D.q.data());if(S.hasb){pwadd(co,si,D.q.data());for(int c=0;c<NC;c++)if(S.bu[c]!=0)for(int i=0;i<N;i++)D.q[i]+=S.rs*S.bu[c]*U3[c*N+i];}ok=dets(D.q.data(),D,grad!=nullptr);val+=D.lg;
  if(grad&&S.hasb){pwback(co,si,D.gq.data(),grad);for(int c=0;c<NC;c++)if(S.bu[c]!=0)for(int i=0;i<N;i++)F3[c*N+i]+=S.rs*S.bu[c]*D.gq[i];}
  if(grad&&tri)threeback(*R,Vc,F3,grad);
  if(grad){for(int i=0;i<N;i++)grad[i]+=D.gq[i];for(int p=0;p<np;p++){int i=S.pi[p],k=S.pk[p];double a=D.gq[2*i]-D.gq[2*k],b=D.gq[2*i+1]-D.gq[2*k+1],c=(a*w.dx[p]+b*w.dy[p])*w.f2[p]/w.r[p];w.e0[p]=w.f1[p]*a+c*w.dx[p];w.e1[p]=w.f1[p]*b+c*w.dy[p];}scat(w.e0.data(),w.e1.data(),grad);}
  return val;}
static double Usum(const double*x){if(S.flat)return 0;double L=S.L,c=0,rs2=S.rs*S.rs;const int*pi=S.pi.data(),*pk=S.pk.data();const char*sm=S.same.data();
  #pragma omp simd reduction(+:c)
  for(int p=0;p<S.np;p++){double a=std::sin(PI/L*(x[2*pi[p]]-x[2*pk[p]])),b=std::sin(PI/L*(x[2*pi[p]+1]-x[2*pk[p]+1])),q=L*L/(PI*PI)*(a*a+b*b);c+=(sm[p]?1./3:1.)*std::sqrt(q)*std::exp(-16*q/rs2);}
  return S.cU*c;}
// forward map with exact log Jacobian; returns false if a step is not positive definite
static bool forward(const double*x,double*y,double&lj,Work&w,bool jac){I N=S.d2,info;memcpy(y,x,8*N);lj=0;if(S.flat)return true;static thread_local V B;B.resize(N*N);
  for(int s=0;s<8;s++){geom(y,w);if(jac)field<1>(w);else field<0>(w);
    if(jac){pairmat(w.h,B.data(),.125,1.);BL(dpotrf)("L",&N,B.data(),&N,&info);if(info)return false;for(int i=0;i<N;i++)lj+=2*std::log(B[i+N*i]);}
    V d(N,0.);scat(w.e0.data(),w.e1.data(),d.data());for(int i=0;i<N;i++)y[i]+=d[i]/8;}
  return true;}

static inline void setfast(bool b){S.fast=b;}
extern "C" {
void setup(int n,int ns,int prof,double rs,const double*cu,const double*ce,const double*csh,const double*css,double Lc){
  scipy_openblas_set_num_threads64_(1);S.n=n;S.nu=n/ns;S.ns=ns;S.d2=2*n;S.rs=rs;S.L=rs*std::sqrt(PI*n);S.Lc=Lc;S.t=PI*26*2500/(2*5382.305237705831)*std::pow(rs/50,1.5);
  S.pi.clear();S.pk.clear();S.same.clear();for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){S.pi.push_back(i);S.pk.push_back(k);S.same.push_back((i<S.nu)==(k<S.nu));}S.np=S.pi.size();
  memcpy(S.cu,cu,18*8);memcpy(S.ce,ce,16*8);memcpy(S.csh,csh,64);memcpy(S.css,css,64);
  double be[6]={.65,1,1.6,2.5,4,6.5},sp[6]={0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325};
  for(int b=0;b<6;b++){S.ab[b]=4*PI*PI*(n/26.)*be[b];S.sb[0][b]=S.sb[1][b]=sp[b];}
  // closed shell orbitals
  std::vector<std::array<int,3>> v;for(int a=-9;a<=9;a++)for(int b=-9;b<=9;b++)v.push_back({a*a+b*b,a,b});std::sort(v.begin(),v.end());S.korb.clear();for(int i=0;i<S.nu;i++){int a=v[i][1],b=v[i][2];if(a>0||(a==0&&b>0))S.korb.push_back({2*PI/S.L*a,2*PI/S.L*b});}
  if((int)S.korb.size()*2+1!=S.nu)fprintf(stderr,"open shell\n");
  // half modes sorted by length
  int M=32;S.mmax=M;std::vector<std::array<int,3>> h;for(int a=0;a<=M;a++)for(int b=-M;b<=M;b++)if((a>0||b>0)&&a*a+b*b<=M*M)h.push_back({a*a+b*b,a,b});std::sort(h.begin(),h.end());
  S.kap=8/S.L;S.ma.clear();S.mb.clear();S.cV.clear();S.cP.clear();S.cF1.clear();S.shell.clear();int sh=-1,last=0;double L=S.L,t=S.t;S.nlow=0;
  for(auto&m:h){double k=2*PI/L*std::sqrt((double)m[0]);double cv=2*PI/(L*L*k)*std::erfc(k/(2*S.kap)); // sum_{i<j} pair -> |rho|^2 on the half set
    double x=k*k*rs*rs/4,cf=-t*2*PI/(L*L*k)*std::erfc(2*std::sqrt(t)*k)*std::exp(-x)*(prof?x:x-x*x/3);
    if(m[0]!=last){sh++;last=m[0];}
    if(cv<1e-15&&std::fabs(cf)<1e-10)continue;
    S.ma.push_back(m[1]);S.mb.push_back(m[2]);S.cV.push_back(cv);S.cP.push_back(-t*cv);S.cF1.push_back(cf);S.shell.push_back(sh<8?sh:-1);if(sh<8)S.nlow++;}
  S.nm=S.ma.size();
  // V = sum_{i<j}[erfc(kap r)/r] + sum_half cV(|rho|^2-n) + const; const: self energy and k=0 term
  double self=-S.kap/std::sqrt(PI)*n; double bg=-PI/(L*L)*n*n/(S.kap*std::sqrt(PI)); double rec=0;for(double c:S.cV)rec+=c*n; double im=0;for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)if(a||b){double R=L*std::sqrt((double)(a*a+b*b));im+=.5*n*std::erfc(S.kap*R)/R;}
  S.vconst=self+bg+rec+im;}
void layer(double pP,double pQ,double sW,double pF,double cU){S.pP=pP;S.pQ=pQ;S.sW=sW;S.pF=pF;S.cU=cU;S.nW=1;S.pw[0]=sW;S.cw[0]=1;buildtab();S.ctot.resize(S.nm);for(int k=0;k<S.nm;k++)S.ctot[k]=pP*S.cP[k]+pF*S.cF1[k]+(S.shell[k]>=0?S.csh[S.shell[k]]:0);}
void layerw(double pP,double pQ,int nW,const double*pw,const double*cw,double pF,double cU){layer(pP,pQ,1.,pF,cU);S.nW=nW;for(int i=0;i<nW;i++){S.pw[i]=pw[i];S.cw[i]=cw[i];}buildtab();}
void settri(const double*t,double cap){S.tri=false;S.cap=cap;int k=0;for(int c=0;c<NC;c++)for(int d=c;d<NC;d++){S.T3[c][d]=t[k++];if(S.T3[c][d]!=0)S.tri=true;}}
int nmodes(){return S.nm;}
void setback(const double*b){S.hasb=false;for(int k=0;k<16;k++){S.bpw[k/8][k%8]=b[k];if(b[k]!=0)S.hasb=true;}for(int c=0;c<NC;c++){S.bu[c]=b[16+c];if(b[16+c]!=0)S.hasb=true;}}
void setspeed(const double*s){memcpy(S.sb,s,12*8);S.flat=true;for(int i=0;i<12;i++)if(s[i]!=0)S.flat=false;}
double cell(){return S.L;}
// exact log psi'(T(x)), log|J|, y
double logpsi(const double*x,double*y,double*lj){Work w(S.np);Det D;bool ok;double c=core(x,nullptr,w,D,0,nullptr,ok);if(!forward(x,y,*lj,w,true)){*lj=BAD;}return c-Usum(x)+Usum(y);}
double coregrad(const double*x,double*g,double jac){Work w(S.np);Det D;bool ok;return core(x,g,w,D,jac,nullptr,ok);}
// HMC in x with the surrogate force and an exact accept step. W walkers. lp holds 2 log psi' + log J.
void hmc(int W,double*X,double*lp,int ntraj,int nleap,double eps,uint64_t seed,double*stat){
  S.fast=false;double acc=0,prob=0,surr=0,cnt=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prob,surr,cnt)
  for(int iw=0;iw<W;iw++){ftz();std::mt19937_64 g(seed*1000003ull+iw*7919ull+17);std::normal_distribution<double> no;std::uniform_real_distribution<double> un;int N=S.d2;Work w(S.np);Det D;V x(X+iw*N,X+(iw+1)*N),v(N),gr(N),z(N),y(N),g0(N);bool ok;
    auto exact=[&](const double*q,double c){double lj;if(!forward(q,y.data(),lj,w,true))return BAD;return 2*(c-Usum(q)+Usum(y.data()))+lj;};
    double s0=2*core(x.data(),g0.data(),w,D,1.,nullptr,ok);double e0=exact(x.data(),core(x.data(),nullptr,w,D,0.,nullptr,ok));
    for(int t=0;t<ntraj;t++){double K=0;for(auto&a:v){a=no(g);K+=a*a/2;}z=x;gr=g0;double h=eps*S.rs*(0.8+0.4*un(g)),s1=0;if(un(g)<0.25)h*=std::pow(10.,-2*un(g));
      // smooth cap on the kick per electron: any force that depends on position only keeps the leapfrog reversible and volume preserving
      auto kick=[&](const V&q){for(int i=0;i<N;i+=2){double a=h*q[i],b=h*q[i+1],f=1/std::sqrt(1+(a*a+b*b)/2.25);v[i]+=f*a;v[i+1]+=f*b;}};int nl=std::max(1,(int)(nleap*(0.5+un(g))));
      ok=true;for(int l=0;l<nl&&ok;l++){kick(gr);for(int i=0;i<N;i++)z[i]+=h*v[i];s1=2*core(z.data(),gr.data(),w,D,1.,nullptr,ok);if(!fin(s1))ok=false;kick(gr);}
      cnt+=1;if(!ok)continue;double K1=0;for(double a:v)K1+=a*a/2;
      double ds=s1-s0-K1+K;double e1=exact(z.data(),core(z.data(),nullptr,w,D,0.,nullptr,ok));double de=e1-e0-K1+K;prob+=std::min(1.,std::exp(de));surr+=std::min(1.,std::exp(ds));
      if(std::log(un(g))<de){x=z;g0=gr;s0=s1;e0=e1;acc+=1;}}
    for(int i=0;i<N;i++)X[iw*N+i]=x[i];lp[iw]=e0;}
  S.fast=false;stat[0]=acc/cnt;stat[1]=prob/cnt;stat[2]=surr/cnt;}
}
#include "measure.inc"
#include "screen.inc"
// The verifier's all-electron or one-electron Metropolis moves: disp (k,nc,2n) unit displacements, logu (k,nc), square cell, positions wrapped as the verifier does
extern "C" void mrun(double*x,double*la,double step,const double*disp,const double*logu,int k,int nc,unsigned char*acc){const int N=S.d2;const double L=S.L,iL=1/L;
  #pragma omp parallel for schedule(dynamic,1)
  for(int c=0;c<nc;c++){ftz();Work w(S.np);Det D;V y(N);double*X=x+(size_t)c*N;for(int t=0;t<k;t++){const double*d=disp+((size_t)t*nc+c)*N;
    for(int i=0;i<N;i++){double f=(X[i]+step*d[i])*iL;f-=std::floor(f);y[i]=f*L;}
    bool ok;double l=core(y.data(),nullptr,w,D,0,nullptr,ok);if(!ok||!fin(l))l=BAD;bool a=logu[(size_t)t*nc+c]<2*(l-la[c]);acc[(size_t)t*nc+c]=a;if(a){memcpy(X,y.data(),8*N);la[c]=l;}}}}
