#include <cmath>
#include <algorithm>
using namespace std;
extern "C" void basis(int n,int count,double c,const double *x0,const double *w,double*out){
 const double L=sqrt(M_PI*n);
 #pragma omp parallel for
 for(int row=0;row<count;row++){
  auto x=x0+2*n*row;auto y=out+row*(2*n+1);fill_n(y,2*n+1,0.);
  for(int i=1;i<n;i++)for(int j=0;j<i;j++){
    double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];a-=L*nearbyint(a/L);b-=L*nearbyint(b/L);
    double r=sqrt(a*a+b*b);if(r>=c||r==0)continue;
    double f=w[8],g=0.;
    for(int t=7;t>=0;t--){g=g*r+f;f=f*r+w[t];}
    double q=r-c,s=((i<n/2)==(j<n/2))?1.:-1.;
    *y+=s*q*q*q*f;
    double h=s*q*q*(3*f+q*g)/r;
    y[1+2*i]+=h*a;y[1+2*j]-=h*a;y[2+2*i]+=h*b;y[2+2*j]-=h*b;
  }
 }
}
