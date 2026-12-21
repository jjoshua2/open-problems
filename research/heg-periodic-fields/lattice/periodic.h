#pragma once
#include <cmath>
#include <algorithm>
#include <complex>
#include <vector>
#include <array>
#include <random>
using namespace std;
using C=complex<double>;
const double pi=M_PI,root3=sqrt(3.);
inline double sq(double x){return x*x;}
// Cube or triangular parallelogram in Cartesian units. Real cutoff and image sums.
template<int D> struct Box {
 double L,alpha,vol,bg;
 int n;
 struct Wave {int a,b,c;double w;};
 vector<Wave> waves;
 Box(int N,double b=4.25):n(N){
    vol=n*(D==3?4*pi/3:pi); L=D==3?cbrt(vol):sqrt(2*vol/root3);
    alpha=b/L; bg=-n*alpha/sqrt(pi)-n*n*(D==3?pi/(2*alpha*alpha):sqrt(pi)/alpha)/vol;
    for(int i=0;i<=10;i++)for(int j=-10;j<=10;j++)for(int k=D==3?-10:0;k<=(D==3?10:0);k++){
        if(!i&&(j<0||(!j&&k<=0)))continue;
        double q=(2*pi/L)*sqrt(i*i+(D==2?sq((2*j-i)/root3):j*j+k*k)),z=q/(2*alpha);
        if(z<6.45)waves.push_back({10+i,10+j,10+k,(D==3?4*pi*exp(-z*z)/sq(q):2*pi*erfc(z)/q)/vol});
    }
 }
 static inline void frac(double& x,double& y){if(D==2){y*=2/root3;x-=y/2;}}
 static inline void cart(double& x,double& y){if(D==2){x+=y/2;y*=root3/2;}}
 // Nearest vector, also for the nonorthogonal lattice.
 inline double delta(const double*x,const double*y,double*d)const{
    double a=x[0]-y[0],b=x[1]-y[1];frac(a,b);a-=nearbyint(a/L)*L;b-=nearbyint(b/L)*L;
    if(D==2){
       if(fabs(2*a+b)>L && fabs(a)>=fabs(b))a-=copysign(L,a);
       else if(fabs(a+2*b)>L)b-=copysign(L,b);
    }
    cart(a,b);d[0]=a;d[1]=b;
    if(D==2)return a*a+b*b;
    double c=x[2]-y[2];d[2]=c-nearbyint(c/L)*L;return a*a+b*b+sq(d[2]);
 }
 double energy(const double*x)const{
    double V=bg;C H[64][D][21];
    for(int i=0;i<n;i++){
       double a=x[D*i],b=x[D*i+1];frac(a,b);
       for(int j=0;j<D;j++){
          double v=2*pi/L*(j==0?a:j==1?b:x[D*i+2]);
          C*u=H[i][j]+10;u[0]=1;u[1]=polar(1.,v);u[-1]=conj(u[1]);
          for(int l=2;l<=10;l++){u[l]=u[l-1]*u[1];u[-l]=conj(u[l]);}
       }
       for(int j=0;j<=i;j++){
          double dx=x[D*i]-x[D*j],dy=x[D*i+1]-x[D*j+1],dz=0.;
          frac(dx,dy);dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);cart(dx,dy);
          if(D==3){dz=x[D*i+2]-x[D*j+2];dz-=L*nearbyint(dz/L);}
          constexpr int t=D==3?1:2;
          for(int k=-t;k<=t;k++)for(int l=-t;l<=t;l++){
             double r2=sq(dx+L*(k+(D==2?.5*l:0)))+sq(dy+L*l*(D==2?.5*root3:1));
             if(r2>2.25*L*L)continue;
             for(int m=D==3?-1:0;m<=(D==3?1:0);m++){
                double q=r2+sq(dz+m*L);
                if(q>0&&q<2.25*L*L){double r=sqrt(q);V+=(i==j?.5:1.)*erfc(alpha*r)/r;}
             }
          }
       }
    }
    for(auto p:waves){
       C rho=0.;for(int i=0;i<n;i++){
          C v=H[i][0][p.a]*H[i][1][p.b];if(D==3)v*=H[i][2][p.c];rho+=v;
       }
       V+=p.w*norm(rho);
    }
    return V;
 }
};
