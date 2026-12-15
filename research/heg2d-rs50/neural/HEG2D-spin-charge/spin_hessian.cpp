// SPDX-License-Identifier: Apache-2.0
// Derivatives of Re rho_a rho_b rho_c averaged over symmetry orbits.
// All matrices are in fractional box coordinates.
#include <cmath>
#include <complex>
using C=std::complex<double>;
constexpr int N=26,M=52;
extern "C" void eval_orbits(int batch,int nk,int nt,int nout,const double *K,
 const double *weights,const int *terms,const double *coeff, const double *x,const double *v,
 double *grad,double *H,double *D){
 for(int s=0;s<batch;s++,x+=M,v+=M,grad+=nout*M,H+=nout*M*M,D+=nout*M*M){
   C z[256][N],dz[256][N],r[256]={},dr[256]={};
   for(int a=0;a<nk;a++){
     for(int i=0;i<N;i++){
       double phase=K[2*a]*x[2*i]+K[2*a+1]*x[2*i+1];
       C p=C(cos(phase),sin(phase))*weights[a*N+i];
       C dp=p*C(0.,K[2*a]*v[2*i]+K[2*a+1]*v[2*i+1]);
       z[a][i]=p;dz[a][i]=dp;r[a]+=p;dr[a]+=dp;
     }
   }
   for(int t=0;t<nt;t++){
     if(coeff[t]==0.)continue;
     int o=terms[4*t+3];
     double *g=grad+o*M,*h=H+o*M*M,*d=D+o*M*M;
     for(int q=0;q<3;q++){
       int a=terms[4*t+q],b=terms[4*t+(q+1)%3],c=terms[4*t+(q+2)%3];
       const double* A=K+2*a;const double* B=K+2*b;
       C p=coeff[t]*r[c],dp=coeff[t]*dr[c], R=p*r[b],S=dp*r[b]+p*dr[b];
       for(int i=0;i<N;i++){
         C value=z[a][i]*R,delta=dz[a][i]*R+z[a][i]*S;
         for(int u=0;u<2;u++){
           g[2*i+u]-=value.imag()*A[u];
           for(int j=0;j<2;j++){
             int l=(2*i+u)*M+2*i+j;
             h[l]-=.5*value.real()*A[u]*A[j];
             d[l]-=.5*delta.real()*A[u]*A[j];
           }
         }
         C l=z[a][i]*p, m=dz[a][i]*p+z[a][i]*dp;
         for(int j=0;j<N;j++){
           double base=(l*z[b][j]).real(),change=(m*z[b][j]+l*dz[b][j]).real();
           for(int u=0;u<2;u++){
             for(int w=0;w<2;w++){
               int idx=(2*i+u)*M+2*j+w;
               h[idx]-=base*A[u]*B[w];
               d[idx]-=change*A[u]*B[w];
             }
           }
         }
       }
     }
   }
   for(int o=0;o<nout;o++){
     double *h=H+o*M*M,*d=D+o*M*M;
     for(int i=0;i<M;i++){
       for(int j=0;j<=i;j++){
         int u=i*M+j,w=j*M+i;
         // Add transpose. Single-mode second derivatives were added
         // with half weight to compensate.
         h[u]=h[w]=h[u]+h[w];d[u]=d[w]=d[u]+d[w];
       }
     }
   }
 }
}
