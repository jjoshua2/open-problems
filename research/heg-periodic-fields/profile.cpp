#include <complex>
#include <cmath>
using namespace std;
using C=complex<double>;
// Real, unnormalized Fourier power and its derivative, one vector per +/- pair.
extern "C" void waves(int d,int n,double k,int count,double*x,int m,int*indices,double*weights,double*out){
 #pragma omp parallel for
 for(int row=0;row<count;row++){
  double *o=out+row*(1+n*d);
  C t[48][3][33];
  for(int i=0;i<n;i++)for(int a=0;a<d;a++){
   auto z=t[i][a]+16;z[0]=1;z[1]=polar(1.,k*x[(row*n+i)*d+a]);z[-1]=conj(z[1]);
   for(int j=2;j<=16;j++){z[j]=z[j-1]*z[1];z[-j]=conj(z[j]);}
  }
  for(int j=0;j<m;j++){
   int *v=indices+j*d;C rho=0,z[48];
   for(int i=0;i<n;i++){
    z[i]=t[i][0][16+v[0]]*t[i][1][16+v[1]];
    if(d==3)z[i]*=t[i][2][16+v[2]];
    rho+=z[i];
   }
   *o+=weights[j]*(norm(rho)-n);
   for(int i=0;i<n;i++){
    double h=-2*k*weights[j]*imag(z[i]*conj(rho));
    for(int a=0;a<d;a++)o[1+i*d+a]+=h*v[a];
   }
  }
 }
}
