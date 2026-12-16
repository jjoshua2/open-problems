// SPDX-License-Identifier: Apache-2.0
// Interpolate the smooth Ewald residual. The singular term is evaluated analytically.
#include <cmath>
static inline int weights(double x,double *coef){
  double u=256*std::abs(x-std::nearbyint(x));
  int a=int(u);
  double t=u-a+3;
  double p=1;
  for(int i=0;i<8;i++){coef[i]=p;p*=t-i;}
  constexpr double q[]={-1./5040,1./720,-1./240,1./144,-1./144,1./240,-1./720,1./5040};
  p=1;
  for(int i=7;i>=0;i--){coef[i]*=p*q[i];p*=t-i;}
  return a;
}
extern "C" void grid_energy(int n,int N,const double *table,const double *x,double *out){
 for(int t=0;t<n;t++,x+=2*N){
   double e=0;
   for(int i=1;i<N;i++)for(int j=0;j<i;j++){
    double a[8],b[8];
    double u=x[2*i]-x[2*j],v=x[2*i+1]-x[2*j+1];
    u-=std::nearbyint(u);v-=std::nearbyint(v);
    int r=weights(u,a),s=weights(v,b);
    double f=1/std::sqrt(u*u+v*v);
    for(int k=0;k<8;k++){
     double h=0;
     for(int l=0;l<8;l++)h+=table[(r+k)*136+s+l]*b[l];
     f+=h*a[k];
    }
    e+=f;
   }
   out[t]=e;
 }
}
