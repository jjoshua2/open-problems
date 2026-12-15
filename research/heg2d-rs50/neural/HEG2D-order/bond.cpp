// SPDX-License-Identifier: Apache-2.0
#include <complex>
#include <cmath>
using Z=std::complex<double>;
constexpr int n=26,m=52,k=4,d=7,nf=k*(d+1);
extern "C" void bonds(int count,const double*width,const double*x,double*F,double*G){
 for(int c=0;c<count;c++,x+=m,F+=nf,G+=nf*m){
  Z env[n][nf]={};
  for(int pass=0;pass<2;pass++)
  for(int i=1;i<n;i++)for(int j=0;j<i;j++){
   double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
   a-=nearbyint(a);b-=nearbyint(b);
   for(int t=-1;t<=1;t++)for(int s=-1;s<=1;s++){
    double u=a+t,v=b+s,r=u*u+v*v;
    for(int l=0;l<k;l++){
      double B=width[l],h=B*r;
      if(h>55)break;
      double f=std::exp(-h);
      if(!pass)F[l]+=f;
      else for(int q=0;q<2;q++){
       double y=-2*B*(q?v:u)*f;
       G[l*m+2*i+q]+=y;G[l*m+2*j+q]-=y;
      }
      Z z(u*sqrt(B),v*sqrt(B)),e(f),p(0.);
      for(int h=0;h<d;h++){
       int idx=(h+1)*k+l;
       int sign=(h%2)?-1:1;
       if(!pass){env[i][idx]+=e;env[j][idx]+=double(sign)*e;}
       else{
        Z w=std::conj(env[i][idx]+double(sign)*env[j][idx]);
        Z grad=sqrt(B)*h*p;
        double dx=2.*(w*(grad-2.*B*u*e)).real(),dy=2.*(w*(Z(0.,1.)*grad-2.*B*v*e)).real();
        double*dst=G+idx*m;
        dst[2*i]+=dx;dst[2*i+1]+=dy;dst[2*j]-=dx;dst[2*j+1]-=dy;
       }
       p=e;e*=z;
      }
    }
   }
  }
  for(int i=0;i<n;i++)for(int l=k;l<nf;l++)F[l]+=std::norm(env[i][l]);
 }
}
