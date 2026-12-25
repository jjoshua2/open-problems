// S=1/2 Heisenberg kernels in a fixed-Sz basis, for ctypes. H = sum_b J_b S_i.S_j
#include <cstdint>
#include <vector>
#include <cstring>
#include <omp.h>
typedef uint32_t u32; typedef int64_t i64;
struct Basis { int n, lo; i64 dim; std::vector<u32> st; std::vector<i64> a, b; };
extern "C" {
void* basis_new(int n, int nup){
  Basis* B=new Basis; B->n=n; B->lo=n/2; int lo=B->lo, hi=n-lo;
  // states ordered by (hi, lo); index = b[hi] + a[lo]
  B->a.assign(1u<<lo,-1); B->b.assign(1u<<hi,0);
  std::vector<i64> cnt(lo+1,0); std::vector<std::vector<u32>> by(lo+1);
  for(u32 x=0;x<(1u<<lo);x++){int p=__builtin_popcount(x); B->a[x]=cnt[p]++; by[p].push_back(x);}
  i64 d=0;
  for(u32 h=0;h<(1u<<hi);h++){int p=nup-__builtin_popcount(h); B->b[h]=d; if(p>=0&&p<=lo) d+=cnt[p];}
  B->dim=d; B->st.resize(d);
  #pragma omp parallel for schedule(dynamic,64)
  for(u32 h=0;h<(1u<<hi);h++){int p=nup-__builtin_popcount(h); if(p<0||p>lo) continue; i64 k=B->b[h];
    for(u32 x:by[p]) B->st[k++]=(h<<lo)|x;}
  return B;
}
i64 basis_dim(void*p){return ((Basis*)p)->dim;}
void basis_free(void*p){delete (Basis*)p;}
// y = sum_b J_b S_i.S_j x
void matvec(void*p,int nb,const int*bi,const int*bj,const double*J,const double*x,double*y){
  Basis&B=*(Basis*)p; int lo=B.lo; u32 ml=(1u<<lo)-1; const i64*a=B.a.data(),*b=B.b.data(); const u32*st=B.st.data();
  std::vector<u32> m(nb); std::vector<double> h(nb); double dg=0;
  for(int k=0;k<nb;k++){m[k]=(1u<<bi[k])|(1u<<bj[k]); h[k]=J[k]*0.5; dg+=J[k]*0.25;}
  #pragma omp parallel for schedule(static)
  for(i64 s=0;s<B.dim;s++){ u32 t=st[s]; double d=dg, o=0;
    for(int k=0;k<nb;k++){ u32 q=t&m[k]; if(q!=0&&q!=m[k]){ d-=h[k]; u32 u=t^m[k]; o+=h[k]*x[b[u>>lo]+a[u&ml]]; } }
    y[s]=d*x[s]+o; }
}
// y = (sum_i v_i Sz_i) x
void szmul(void*p,const double*v,const double*x,double*y){
  Basis&B=*(Basis*)p; int n=B.n;
  #pragma omp parallel for schedule(static)
  for(i64 s=0;s<B.dim;s++){ u32 t=B.st[s]; double d=0; for(int i=0;i<n;i++) d+=((t>>i)&1)?v[i]:-v[i]; y[s]=0.5*d*x[s]; }
}
// C_ij = <Sz_i Sz_j>
void szcorr(void*p,const double*x,double*C){
  Basis&B=*(Basis*)p; int n=B.n; std::vector<double> T(n*n,0.0);
  #pragma omp parallel
  { std::vector<double> c(n*n,0.0);
    #pragma omp for schedule(static)
    for(i64 s=0;s<B.dim;s++){ u32 t=B.st[s]; double w=x[s]*x[s]*0.25;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) c[i*n+j]+= (((t>>i)^(t>>j))&1)?-w:w; }
    #pragma omp critical
    for(int k=0;k<n*n;k++) T[k]+=c[k]; }
  for(int i=0;i<n;i++){C[i*n+i]=0.25; for(int j=i+1;j<n;j++) C[i*n+j]=C[j*n+i]=T[i*n+j];}
}
double dot(i64 n,const double*x,const double*y){double r=0;
  #pragma omp parallel for reduction(+:r) schedule(static)
  for(i64 i=0;i<n;i++) r+=x[i]*y[i]; return r;}
void axpy(i64 n,double a,const double*x,double*y){
  #pragma omp parallel for schedule(static)
  for(i64 i=0;i<n;i++) y[i]+=a*x[i];}
}
