// Values only. Use opposite Fourier modes exactly once per configuration.
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>
using C=std::complex<double>;
extern "C" void scalar_rows(int rows,int n,int nq,const double *B,const int *g,
      const int *opp,int nf,int nt,const int *term,const double *coef,
      const double *x,double *out) {
  #pragma omp parallel
  {
    std::vector<C> phases(2*65*n), rho(nq);
    #pragma omp for schedule(static)
    for (int b=0;b<rows;b++) {
      auto v=out+(size_t)b*nf;
      std::fill_n(v,nf,0.);
      const auto X=x+(size_t)b*n*2;
      for(int j=0;j<2;j++)for(int i=0;i<n;i++){
        auto mid=phases.data()+(65*j+32)*n+i;
        C e=std::polar(1.,X[2*i]*B[2*j]+X[2*i+1]*B[2*j+1]);
        C a=1.;
        *mid=a;
        for(int z=1;z<=32;z++){
          a*=e;
          mid[z*n]=a;
          mid[-z*n]=std::conj(a);
        }
      }
      for(int k=0;k<nq;k++){
        if(opp[k]<k) continue;
        const auto p=phases.data()+(32+g[2*k])*n;
        const auto q=phases.data()+(97+g[2*k+1])*n;
        C r=0.;
        for(int i=0;i<n;i++) r+=p[i]*q[i];
        rho[k]=r;
        rho[opp[k]]=std::conj(r);
      }
      for(int z=0;z<nt;z++){
        const int *s=term+4*z;
        C f=rho[s[1]]*rho[s[2]];
        if(s[3]>=0) f*=rho[s[3]];
        v[s[0]]+=f.real()*coef[z];
      }
    }
  }
}
