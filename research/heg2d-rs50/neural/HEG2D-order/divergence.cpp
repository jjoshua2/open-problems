// SPDX-License-Identifier: Apache-2.0
#include <cmath>
constexpr double pi=3.141592653589793,b=8*pi*pi,c=-pi/(6*26);
extern "C" void gradient(int n,const double*x,double*G){
 for(int k=0;k<n;k++,x+=52,G+=52)for(int i=1;i<26;i++)for(int j=0;j<i;j++){
    double a=x[2*i]-x[2*j],d=x[2*i+1]-x[2*j+1];
    a-=std::nearbyint(a);d-=std::nearbyint(d);
    for(int r=-1;r<=1;r++)for(int t=-1;t<=1;t++){
        double u=a+r,v=d+t,z=b*(u*u+v*v);
        if(z>45)continue;
        double factor=8*b*c*(z-2)*std::exp(-z);
        G[2*i]+=factor*u; G[2*i+1]+=factor*v;
        G[2*j]-=factor*u; G[2*j+1]-=factor*v;
    }
 }
}
