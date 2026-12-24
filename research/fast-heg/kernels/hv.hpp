// Forward-Laplacian building blocks for wave functions made of pair functions, per-electron sums and determinants.
// Define N (electrons) and DIM before including. Value-only types (vd, double) drive the sampler, jets the local energy.
#pragma once
#include <cmath>
#include <cstring>
#include <algorithm>
#include <immintrin.h>
typedef double vd __attribute__((vector_size(64)));
typedef long long vl __attribute__((vector_size(64)));
extern "C" { __m512d _ZGVeN8v_exp(__m512d); __m512d _ZGVeN8v_sin(__m512d); __m512d _ZGVeN8v_cos(__m512d); __m512d _ZGVeN8v_tanh(__m512d); __m512d _ZGVeN8v_log(__m512d); __m512d _ZGVeN8v_erfc(__m512d);}
constexpr int NP=(N+7)/8*8, D=DIM*NP, NV=NP/8;
#define AL __attribute__((aligned(64)))
#define IN static inline __attribute__((always_inline))
IN vd V(double a){return vd{a,a,a,a,a,a,a,a};}
IN vd vload(const double*p){return (vd)_mm512_load_pd(p);} IN void vstore(double*p,vd a){_mm512_store_pd(p,(__m512d)a);}
IN double hsum(vd a){return _mm512_reduce_add_pd((__m512d)a);} IN double hsum(double a){return a;}
IN vd vexp(vd a){return (vd)_ZGVeN8v_exp((__m512d)a);} IN vd vsqrt(vd a){return (vd)_mm512_sqrt_pd((__m512d)a);} IN vd vtanh(vd a){return (vd)_ZGVeN8v_tanh((__m512d)a);}
IN vd vsin(vd a){return (vd)_ZGVeN8v_sin((__m512d)a);} IN vd vcos(vd a){return (vd)_ZGVeN8v_cos((__m512d)a);} IN vd vlog(vd a){return (vd)_ZGVeN8v_log((__m512d)a);}
IN vd vround(vd a){return (vd)_mm512_roundscale_pd((__m512d)a,0);}
IN double vexp(double a){return exp(a);} IN double vsqrt(double a){return sqrt(a);} IN double vtanh(double a){return tanh(a);} IN double vlog(double a){return log(a);}
IN double vsin(double a){return sin(a);} IN double vcos(double a){return cos(a);}
// ---------------- pair jets: value, gradient in the displacement, Laplacian in the displacement
struct P{vd v,g[DIM],l;};
IN P operator+(P a,const P&b){a.v+=b.v;for(int k=0;k<DIM;k++)a.g[k]+=b.g[k];a.l+=b.l;return a;}
IN P operator-(P a,const P&b){a.v-=b.v;for(int k=0;k<DIM;k++)a.g[k]-=b.g[k];a.l-=b.l;return a;}
IN P operator*(P a,vd s){a.v*=s;for(int k=0;k<DIM;k++)a.g[k]*=s;a.l*=s;return a;}
IN P operator*(P a,double s){return a*V(s);} IN P operator*(double s,P a){return a*V(s);}
IN P operator+(P a,double s){a.v+=s;return a;} IN P operator-(P a,double s){a.v-=s;return a;} IN P operator+(double s,P a){return a+s;} IN P operator-(double s,P a){a=a*(-1.);a.v+=s;return a;}
IN P operator*(const P&a,const P&b){P r;r.v=a.v*b.v;vd t=V(0);for(int k=0;k<DIM;k++){r.g[k]=a.v*b.g[k]+b.v*a.g[k];t+=a.g[k]*b.g[k];}r.l=a.v*b.l+b.v*a.l+2*t;return r;}
IN P fun(const P&a,vd f,vd f1,vd f2){P r;r.v=f;vd t=V(0);for(int k=0;k<DIM;k++){r.g[k]=f1*a.g[k];t+=a.g[k]*a.g[k];}r.l=f1*a.l+f2*t;return r;}
IN P sel(__mmask8 m,const P&a,const P&b){P r;r.v=(vd)_mm512_mask_blend_pd(m,(__m512d)b.v,(__m512d)a.v);for(int k=0;k<DIM;k++)r.g[k]=(vd)_mm512_mask_blend_pd(m,(__m512d)b.g[k],(__m512d)a.g[k]);r.l=(vd)_mm512_mask_blend_pd(m,(__m512d)b.l,(__m512d)a.l);return r;}
IN vd sel(__mmask8 m,vd a,vd b){return (vd)_mm512_mask_blend_pd(m,(__m512d)b,(__m512d)a);}
IN vd val(vd a){return a;} IN vd val(const P&a){return a.v;}
IN __mmask8 lt(vd a,vd b){return _mm512_cmp_pd_mask((__m512d)a,(__m512d)b,_CMP_LT_OQ);}
IN void cst(vd&r,double s){r=V(s);} IN void cst(P&r,double s){r.v=V(s);for(int k=0;k<DIM;k++)r.g[k]=V(0);r.l=V(0);}
IN void var(vd&r,vd d,int){r=d;} IN void var(P&r,vd d,int k){cst(r,0);r.v=d;r.g[k]=V(1);}
IN P Exp(const P&a){vd e=vexp(a.v);return fun(a,e,e,e);} IN vd Exp(vd a){return vexp(a);} IN double Exp(double a){return exp(a);}
IN P Sqrt(const P&a){vd s=vsqrt(a.v),i=1/s;return fun(a,s,.5*i,-.25*i*i*i);} IN vd Sqrt(vd a){return vsqrt(a);} IN double Sqrt(double a){return sqrt(a);}
IN P Inv(const P&a){vd i=1/a.v;return fun(a,i,-i*i,2*i*i*i);} IN vd Inv(vd a){return 1/a;} IN double Inv(double a){return 1/a;}
IN P Sin(const P&a){vd s=vsin(a.v),c=vcos(a.v);return fun(a,s,c,-s);} IN vd Sin(vd a){return vsin(a);}
IN P Cos(const P&a){vd s=vsin(a.v),c=vcos(a.v);return fun(a,c,-s,-c);} IN vd Cos(vd a){return vcos(a);}
IN P Tanh(const P&a){vd t=vtanh(a.v),d=1-t*t;return fun(a,t,d,-2*t*d);} IN vd Tanh(vd a){return vtanh(a);} IN double Tanh(double a){return tanh(a);}
// ---------------- dense jets: value, gradient in all coordinates (component k of electron j at k*NP+j), Laplacian
struct AL J{double v,l;AL double g[D];};
IN void zero(double&a){a=0;} IN void zero(J&a){memset(&a,0,sizeof(J));}
#define LP _Pragma("omp simd") for(int q=0;q<D;q++)
IN J operator+(const J&a,const J&b){J r;r.v=a.v+b.v;r.l=a.l+b.l;LP r.g[q]=a.g[q]+b.g[q];return r;}
IN J operator-(const J&a,const J&b){J r;r.v=a.v-b.v;r.l=a.l-b.l;LP r.g[q]=a.g[q]-b.g[q];return r;}
IN J operator*(const J&a,double s){J r;r.v=a.v*s;r.l=a.l*s;LP r.g[q]=a.g[q]*s;return r;} IN J operator*(double s,const J&a){return a*s;}
IN J operator+(J a,double s){a.v+=s;return a;} IN J operator-(J a,double s){a.v-=s;return a;} IN J operator+(double s,const J&a){return a+s;} IN J operator-(double s,const J&a){return a*(-1.)+s;}
IN double dot(const double*a,const double*b){double t=0;
_Pragma("omp simd reduction(+:t)") for(int q=0;q<D;q++)t+=a[q]*b[q];return t;}
IN J operator*(const J&a,const J&b){J r;r.v=a.v*b.v;LP r.g[q]=a.v*b.g[q]+b.v*a.g[q];r.l=a.v*b.l+b.v*a.l+2*dot(a.g,b.g);return r;}
IN J& operator+=(J&a,const J&b){a.v+=b.v;a.l+=b.l;LP a.g[q]+=b.g[q];return a;}
IN void axpy(J&a,double s,const J&b){a.v+=s*b.v;a.l+=s*b.l;LP a.g[q]+=s*b.g[q];} IN void axpy(double&a,double s,double b){a+=s*b;}
// a += s * b * c
IN void addmul(J&a,double s,const J&b,const J&c){double bv=s*b.v,cv=s*c.v;a.v+=bv*c.v;LP a.g[q]+=bv*c.g[q]+cv*b.g[q];a.l+=bv*c.l+cv*b.l+2*s*dot(b.g,c.g);} IN void addmul(double&a,double s,double b,double c){a+=s*b*c;}
IN J fun(const J&a,double f,double f1,double f2){J r;r.v=f;LP r.g[q]=f1*a.g[q];r.l=f1*a.l+f2*dot(a.g,a.g);return r;}
IN J Exp(const J&a){double e=exp(a.v);return fun(a,e,e,e);} IN J Sqrt(const J&a){double s=sqrt(a.v);return fun(a,s,.5/s,-.25/(s*s*s));}
IN J Inv(const J&a){double i=1/a.v;return fun(a,i,-i*i,2*i*i*i);} IN J Tanh(const J&a){double t=tanh(a.v),d=1-t*t;return fun(a,t,d,-2*t*d);}
IN J Sin(const J&a){double s=sin(a.v),c=cos(a.v);return fun(a,s,c,-s);} IN J Cos(const J&a){double s=sin(a.v),c=cos(a.v);return fun(a,c,-s,-c);}
IN double Sin(double a){return sin(a);} IN double Cos(double a){return cos(a);}
IN double val(double a){return a;} IN double val(const J&a){return a.v;}
// Z += sum over the pack of a pair function of d = r_i - r_j (j in the pack jv)
IN void acc(double&Z,int,int,vd p){Z+=hsum(p);}
IN void acc(J&Z,int i,int jv,const P&p){Z.v+=hsum(p.v);Z.l+=2*hsum(p.l);for(int k=0;k<DIM;k++){double*g=Z.g+k*NP;vstore(g+8*jv,vload(g+8*jv)-p.g[k]);g[i]+=hsum(p.g[k]);}}
// ---------------- LU
template<int M> IN double lu_inv(double*A,double*B,int n,double&sign,bool inv){ // A row-major n x n (stride M); returns log|det|; B=A^-1
  int piv[M];double la=0;sign=1;
  for(int c=0;c<n;c++){int p=c;double b=fabs(A[c*M+c]);for(int r=c+1;r<n;r++)if(fabs(A[r*M+c])>b){b=fabs(A[r*M+c]);p=r;}
    piv[c]=p;if(p!=c){for(int k=0;k<n;k++)std::swap(A[c*M+k],A[p*M+k]);sign=-sign;}
    double d=A[c*M+c];if(d<0)sign=-sign;la+=log(fabs(d));double id=1/d;
    for(int r=c+1;r<n;r++){double f=A[r*M+c]*=id;double*__restrict x=A+r*M;const double*y=A+c*M;
      _Pragma("omp simd") for(int k=c+1;k<n;k++)x[k]-=f*y[k];}}
  if(!inv)return la;
  memset(B,0,sizeof(double)*M*n);for(int i=0;i<n;i++)B[i*M+i]=1;
  for(int c=0;c<n;c++)if(piv[c]!=c)for(int k=0;k<n;k++)std::swap(B[c*M+k],B[piv[c]*M+k]);
  for(int c=0;c<n;c++)for(int r=c+1;r<n;r++){double f=A[r*M+c];double*__restrict x=B+r*M;const double*y=B+c*M;_Pragma("omp simd") for(int k=0;k<n;k++)x[k]-=f*y[k];}
  for(int c=n-1;c>=0;c--){double id=1/A[c*M+c];double*yc=B+c*M;_Pragma("omp simd") for(int k=0;k<n;k++)yc[k]*=id;
    for(int r=0;r<c;r++){double f=A[r*M+c];double*__restrict x=B+r*M;_Pragma("omp simd") for(int k=0;k<n;k++)x[k]-=f*yc[k];}}
  return la;}
// log|det| of real plane waves 1, cos(k.y), sin(k.y) (columns) for electrons a0..a0+n-1 at backflow positions y[i][k]; adds to out
template<int M> void pwdet(const double*kv,int nk,int a0,int n,const double (*y)[DIM],double&out,double&sign){
  static thread_local AL double A[M*M],ph[M],s[M],c[M];
  for(int i=0;i<n;i++){for(int k=0;k<nk;k++){double t=0;for(int a=0;a<DIM;a++)t+=kv[k*DIM+a]*y[a0+i][a];ph[k]=t;}
    for(int k=0;k<nk;k+=8){vstore(s+k,vsin(vload(ph+k)));vstore(c+k,vcos(vload(ph+k)));}
    A[i*M]=1;for(int k=0;k<nk;k++){A[i*M+1+k]=c[k];A[i*M+1+nk+k]=s[k];}}
  double sg;out+=lu_inv<M>(A,A,n,sg,false);sign*=sg;}
template<int M> void pwdet(const double*kv,int nk,int a0,int n,const J (*y)[DIM],J&out,double&sign){
  static thread_local AL double A[M*M],B[M*M],BT[M*M],ph[M],s[M],c[M],dA[DIM][M*M],F[DIM][M*M],kk[M];
  for(int i=0;i<n;i++){for(int k=0;k<nk;k++){double t=0;for(int a=0;a<DIM;a++)t+=kv[k*DIM+a]*y[a0+i][a].v;ph[k]=t;}
    for(int k=0;k<nk;k+=8){vstore(s+k,vsin(vload(ph+k)));vstore(c+k,vcos(vload(ph+k)));}
    A[i*M]=1;for(int k=0;k<nk;k++){A[i*M+1+k]=c[k];A[i*M+1+nk+k]=s[k];}
    for(int a=0;a<DIM;a++){dA[a][i*M]=0;for(int k=0;k<nk;k++){dA[a][i*M+1+k]=-kv[k*DIM+a]*s[k];dA[a][i*M+1+nk+k]=kv[k*DIM+a]*c[k];}}}
  static thread_local AL double A0[M*M];memcpy(A0,A,sizeof A);
  double sg;out.v+=lu_inv<M>(A,B,n,sg,true);sign*=sg;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)BT[j*M+i]=B[i*M+j];
  for(int a=0;a<DIM;a++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){double t=0;const double*u=dA[a]+i*M,*w=BT+j*M;_Pragma("omp simd reduction(+:t)") for(int k=0;k<n;k++)t+=u[k]*w[k];F[a][i*M+j]=t;}
  for(int i=0;i<n;i++)for(int a=0;a<DIM;a++){double G=F[a][i*M+i];const J&Y=y[a0+i][a];out.l+=G*Y.l;LP out.g[q]+=G*Y.g[q];}
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double W[DIM][DIM];for(int a=0;a<DIM;a++)for(int b=0;b<DIM;b++)W[a][b]=dot(y[a0+i][a].g,y[a0+j][b].g);
    double t=0;for(int a=0;a<DIM;a++)for(int b=0;b<DIM;b++)t-=F[a][i*M+j]*F[b][j*M+i]*W[a][b];
    out.l+=(i==j?1:2)*t;
    if(i==j){for(int k=0;k<nk;k++){double z=0;for(int a=0;a<DIM;a++)for(int b=0;b<DIM;b++)z+=kv[k*DIM+a]*kv[k*DIM+b]*W[a][b];kk[k]=z;}
      double u=0;for(int k=0;k<nk;k++)u-=kk[k]*(A0[i*M+1+k]*BT[i*M+1+k]+A0[i*M+1+nk+k]*BT[i*M+1+nk+k]);out.l+=u;}}
}
