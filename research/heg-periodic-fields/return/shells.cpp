// First eight square shells in the half-plane convention of the base kernel.
#include <cmath>
#include <complex>
using Z=std::complex<double>;
extern "C" void shells(int n,double L,int batch,double *x,double *y){
 const int ms[]={1,2,4,5,8,9,10,13};
 #pragma omp parallel for
 for(int t=0;t<batch;t++){
   double *p=x+2*n*t;
   double k=2*M_PI/L;
   Z u[116][2][7],z[116];
   for(int i=0;i<n;i++)for(int a=0;a<2;a++){
     Z* q=u[i][a]+3;
     q[0]=1;q[1]=std::polar(1.,k*p[2*i+a]);
     q[2]=q[1]*q[1];q[3]=q[1]*q[2];
     for(int j=1;j<=3;j++)q[-j]=conj(q[j]);
   }
   for(int a=0;a<=3;a++)for(int b=-3;b<=3;b++){
      if((a==0 && b<=0)||a*a+b*b>13)continue;
      int h=0;while(h<8 && ms[h]!=a*a+b*b)h++;
      if(h==8)continue;
      double *f=y+(8*t+h)*(2*n+1);
      Z r=0;
      for(int i=0;i<n;i++)r+=(z[i]=u[i][0][a+3]*u[i][1][b+3]);
      f[0]+=norm(r)-n;
      for(int i=0;i<n;i++){
         double d=-2*k*imag(z[i]*conj(r));
         f[1+2*i]+=d*a;f[2+2*i]+=d*b;
      }
   }
 }
}
