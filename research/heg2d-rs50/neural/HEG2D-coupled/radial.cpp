// SPDX-License-Identifier: Apache-2.0
// Periodic Gaussian in real space. Include neighboring images through 1.5 box lengths.
#include <cmath>
constexpr double pi=3.14159265358979323846;
constexpr int n=26,m=52;
extern "C" void radial(int spin,double beta,int count,const double *x,const double *v,double *u,double *g,double *h,double *d){
 const double b=4*pi*pi*beta;
 for(int s=0;s<count;s++,x+=m,v+=m,g+=m,h+=m*m,d+=m*m){
  double val=2*pi-n*.5;
  for(int i=1;i<n;i++)for(int j=0;j<i;j++){
   double z[2],w[2];
   for(int a=0;a<2;a++){
    double r=x[2*i+a]-x[2*j+a];z[a]=r-std::nearbyint(r);w[a]=v[2*i+a]-v[2*j+a];
   }
   for(int k=-1;k<=1;k++)for(int l=-1;l<=1;l++){
    double r[]={z[0]+k,z[1]+l};
    double a2=b*(r[0]*r[0]+r[1]*r[1]); if(a2>45)continue; double f=std::exp(-a2); if(spin && i>=13 && j<13)f=-f;
    val+=(4*pi/n)*f;
    double c=(-pi/(6*n))*f,q=-2*b*(r[0]*w[0]+r[1]*w[1]);
    for(int a=0;a<2;a++){
     g[2*i+a]+=c*r[a];g[2*j+a]-=c*r[a];
     for(int t=0;t<2;t++){
      double A=c*((a==t)-2*b*r[a]*r[t]),B=q*A-2*b*c*(w[a]*r[t]+r[a]*w[t]);
      auto add=[&](double *y,double value){
       y[(2*i+a)*m+2*i+t]+=value;y[(2*j+a)*m+2*j+t]+=value;
       y[(2*i+a)*m+2*j+t]-=value;y[(2*j+a)*m+2*i+t]-=value;
      };
      add(h,A);add(d,B);
     }
    }
   }
  }
  u[s]=val;
 }
}
