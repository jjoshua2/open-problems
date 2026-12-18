// Piecewise-linear charge and spin spectra in spacing units. Last knot fixed to zero.
#include <cmath>
#include <complex>
using namespace std;
extern "C" void bands(int n,double k,int count,double*x,double*out){
 using C=complex<double>;
 #pragma omp parallel for
 for(int row=0;row<count;row++){
  C t[116][2][41],z[116];
  for(int i=0;i<n;i++)for(int a=0;a<2;a++){
   C*w=t[i][a]+20;w[0]=1;w[1]=polar(1.,k*x[(row*n+i)*2+a]);
   for(int j=2;j<=20;j++)w[j]=w[j-1]*w[1];
   for(int j=1;j<=20;j++)w[-j]=conj(w[j]);
  }
  for(int a=0;a<=20;a++)for(int b=-20;b<=20;b++){
   double q=sqrt(a*a+b*b)*k/.75;
   if((a==0&&b<=0)||q>=8)continue;
   int j=int(q);
   C up=0,dn=0;
   for(int i=0;i<n;i++){
     z[i]=t[i][0][a+20]*t[i][1][b+20];
     (i<n/2?up:dn)+=z[i];
   }
   for(int s=0;s<2;s++){
     C u=s?up-dn:up+dn;
     for(int l=j;l<=j+1&&l<8;l++){
       double *f=out+(16*row+s*8+l)*(1+2*n);
       double w=1-abs(q-l);
       f[0]+=w*(norm(u)-n);
       for(int i=0;i<n;i++){
         double h=(s&&i>=n/2?2:-2)*k*w*imag(z[i]*conj(u));
         f[1+2*i]+=a*h;f[2+2*i]+=b*h;
       }
     }
   }
  }
 }
}
