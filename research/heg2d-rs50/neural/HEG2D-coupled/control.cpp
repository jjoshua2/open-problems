// SPDX-License-Identifier: Apache-2.0
#include <cmath>
// Divergence identity in final coordinates, two spin channels sharing pair distances.
extern "C" void control(int n,int m,const double*width,const double*x,const double*u,double*out){
 constexpr double pi=3.141592653589793;
 for(int t=0;t<n;t++,x+=52,u+=52,out+=2*m)
 for(int i=1;i<26;i++)for(int j=0;j<i;j++){
   double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
   a-=std::nearbyint(a);b-=std::nearbyint(b);
   double s=(i>=13 && j<13)?-1.:1.;
   for(int k=-1;k<=1;k++)for(int l=-1;l<=1;l++){
     double r=a+k,h=b+l,w=4*pi*pi*(r*r+h*h);
     double g=r*(u[2*i]-u[2*j])+h*(u[2*i+1]-u[2*j+1]);
     for(int q=0;q<m;q++){
       double z=width[q]*w;
       if(z>45)break;
       double c=-pi/(3*26)*std::exp(-z)*(2-2*z+g);
       out[q]+=c;out[q+m]+=s*c;
     }
   }
 }
}
