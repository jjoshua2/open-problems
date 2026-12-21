// Periodic Catmull-Rom interpolation. The grid is an FFT of signed annulus weights.
#include <cmath>
#include <algorithm>
using namespace std;
inline double mix(double a,double b,double c,double d,double t){
 return b+.5*t*((c-a)+t*((2*a-5*b+4*c-d)+t*(-a+3*b-3*c+d)));
}
extern "C" void split(int n,int count,int H,const double *x0,const double *table,double *out){
 const double L=sqrt(M_PI*n),k=H/L;
 #pragma omp parallel for
 for(int row=0;row<count;row++){
  auto x=x0+2*n*row;double y[8]={};
  for(int i=1;i<n;i++)for(int j=0;j<i;j++){
    double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
    a=fabs(a-L*nearbyint(a/L));b=fabs(b-L*nearbyint(b/L));double q=a*a+b*b;
    int bin=(q>=2.75*2.75)+(q>=4*4)+(q>=6*6);
    a*=k;b*=k;int u=int(a),v=int(b);a-=u;b-=v;
    double r[4];auto p=table+u*(H+4)+v;
    for(int t=0;t<4;t++,p+=H+4)r[t]=mix(p[0],p[1],p[2],p[3],b);
    y[bin+4*((i<n/2)!=(j<n/2))]+=mix(r[0],r[1],r[2],r[3],a);
  }
  for(int j=0;j<8;j++)out[row*8+j]=2*y[j]/n;
 }
}
