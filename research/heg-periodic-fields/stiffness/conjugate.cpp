// Two sufficient statistics in scaled coordinates. The Slater and backflow terms cancel.
#include <cmath>
#include <algorithm>
#include <complex>
#include <vector>
using namespace std;
using C=complex<double>;
constexpr int B=15;
extern "C" void measure(int n,int count,const double *x0,const double *parameters,double *out){
 const double L=sqrt(M_PI*n),k=2*M_PI/L;
 const int width=2+2*(B*B+1);
 int shell[14]={-1,0,1,-1,2,3,-1,-1,4,5,6,-1,-1,7};
 #pragma omp parallel for
 for(int row=0;row<count;row++){
    auto x=x0+2*n*row;auto y=out+row*width;fill_n(y,width,0.);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];a-=L*nearbyint(a/L);b-=L*nearbyint(b/L);
       double d=sqrt(a*a+b*b),c=d-parameters[44];if(c>=0)continue;
       int idx=(i<n/2)!=(j<n/2);
       for(int u=0;u<2;u++){
         auto p=parameters+9*(idx+2*u);double z=0;
         for(int t=8;t>=0;t--)z=d*z+p[t];
         y[u]+=c*c*c*z;
       }
    }
    C t[116][2][2*B+1];
    for(int j=0;j<n;j++)for(int l=0;l<2;l++){
     C* a=t[j][l]+B;a[0]=1.;a[1]=polar(1.,k*x[2*j+l]);a[-1]=conj(a[1]);
     for(int h=2;h<=B;h++){a[h]=a[h-1]*a[1];a[-h]=conj(a[h]);}
    }
    for(int a=0;a<=B;a++)for(int b=a?-B:1;b<=B;b++){
       int h=a*a+b*b;if(h>B*B)continue;
       C up=0,down=0;
       for(int j=0;j<n;j++)(j<n/2?up:down)+=t[j][0][a+B]*t[j][1][b+B];
       double u=norm(up+down);
       y[2+2*h]+=norm(up-down)/n;y[3+2*h]+=u/n;
       if(h<=13)y[0]+=parameters[36+shell[h]]*(u-n);
    }
 }
}
