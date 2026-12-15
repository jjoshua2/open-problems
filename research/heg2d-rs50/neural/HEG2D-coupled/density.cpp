// SPDX-License-Identifier: Apache-2.0
#include "direct_weight.cpp"
extern "C" double baseline(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,const double*a,double*x){
 double v[m]={};
 double w=common(input,nk,nt,K,terms,coeff,amp,x);
 for(int k=0;k<8;k++){
   double h[m*m]={},d[m*m]={},g[m]={},f[m]={},q[m*m]={},U,V;
   scaled(1.,1,x,v,&U,f,q,d);
   scaled(2.,1,x,v,&V,g,h,d);
   w-=4*(k?(a[2]*U+a[3]*V)/7.:a[0]*U+a[1]*V);
   for(double &r:h)r*=1.5;
   for(double &r:g)r*=1.5;
   w+=step(x,g,h);
 }
 return w;
}

extern "C" double density(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,const double*a){
 double x[m];
 return baseline(input,nk,nt,K,terms,coeff,amp,a,x);
}
