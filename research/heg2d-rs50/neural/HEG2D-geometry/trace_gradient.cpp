// SPDX-License-Identifier: Apache-2.0
// Gradient of tr(W Hess F), with symmetric W held fixed. At W=(I+H)^-1
// this is the derivative of log det(I+H).
#include <cmath>
#include <complex>
using C=std::complex<double>;
constexpr int N=26,M=52;
extern "C" void logderiv(int batch,int nk,int nt,const double* K,const int* terms,
 const double* coeff,const double* x,const double* W,double* grad) {
 for(int s=0;s<batch;s++,x+=M,W+=M*M,grad+=M){
   C z[128][N],r[128]={},dr[128]={},dz[128][N]={};
   for(int a=0;a<nk;a++) for(int i=0;i<N;i++){
     double phase=K[2*a]*x[2*i]+K[2*a+1]*x[2*i+1];
     z[a][i]=C(cos(phase),sin(phase))/sqrt(26.);
     r[a]+=z[a][i];
   }
   for(int t=0;t<nt;t++) for(int q=0;q<3;q++){
     int a=terms[3*t+q],b=terms[3*t+(q+1)%3],c=terms[3*t+(q+2)%3];
     const double *A=K+2*a,*B=K+2*b;
     C diag=0.,cross=0.;
     for(int i=0;i<N;i++){
       const double *row=W+2*i*M;
       double d=coeff[t]*(A[0]*(A[0]*row[2*i]+A[1]*row[2*i+1])
                         +A[1]*(A[0]*row[M+2*i]+A[1]*row[M+2*i+1]));
       dz[a][i]+=d*r[b]*r[c];
       diag+=d*z[a][i];
       C sum=0.,val=2.*coeff[t]*z[a][i]*r[c];
       for(int j=0;j<N;j++){
          double entry=A[0]*(B[0]*row[2*j]+B[1]*row[2*j+1])
                      +A[1]*(B[0]*row[M+2*j]+B[1]*row[M+2*j+1]);
          sum+=entry*z[b][j];
          dz[b][j]+=entry*val;
       }
       dz[a][i]+=2.*coeff[t]*r[c]*sum;
       cross+=2.*coeff[t]*z[a][i]*sum;
     }
     dr[b]+=diag*r[c];
     dr[c]+=diag*r[b]+cross;
   }
   for(int a=0;a<nk;a++)for(int i=0;i<N;i++){
     double d=(z[a][i]*(dz[a][i]+dr[a])).imag();
     grad[2*i]+=d*K[2*a];
     grad[2*i+1]+=d*K[2*a+1];
   }
 }
}
