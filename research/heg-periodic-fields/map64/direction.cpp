// SPDX-License-Identifier: Apache-2.0
// Extend guide31/values.cpp to directional derivatives. Use opposite Fourier modes exactly once per configuration.
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>
using C=std::complex<double>;
extern "C" void tangent_rows(int rows,int n,int nq,const double *B,const int *g,
      const int *opp,int nf,int nt,const int *term,const double *coef,
      const double *x,const double *kvec,const double *direction,double *out) {
  #pragma omp parallel
  {
    std::vector<C> phases(2*65*n), rho(nq), dr(nq);
    #pragma omp for schedule(static)
    for (int b=0;b<rows;b++) {
      auto v=out+(size_t)b*nf*2;
      std::fill_n(v,2*nf,0.);
      const auto U=direction+(size_t)b*n*2;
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
        C r=0.,h=0.;
        for(int i=0;i<n;i++){
          C z=p[i]*q[i];
          r+=z;
          h+=z*(U[2*i]*kvec[2*k]+U[2*i+1]*kvec[2*k+1]);
        }
        dr[k]=C(-h.imag(),h.real());
        dr[opp[k]]=std::conj(dr[k]);
        rho[k]=r;
        rho[opp[k]]=std::conj(r);
      }
      for(int z=0;z<nt;z++){
        const int *s=term+4*z;
        C f=rho[s[1]]*rho[s[2]];
        C d=dr[s[1]]*rho[s[2]]+rho[s[1]]*dr[s[2]];
        if(s[3]>=0) {
          d=d*rho[s[3]]+f*dr[s[3]];
          f*=rho[s[3]];
        }
        v[nf+s[0]]+=d.real()*coef[z];
        v[s[0]]+=f.real()*coef[z];
      }
    }
  }
}
