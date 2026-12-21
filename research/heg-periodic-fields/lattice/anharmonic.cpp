#include "periodic.h"
template<int D> void coul(int n,int m,double b,double*X,double*Y){
 Box<D> cell(n,b);
 #pragma omp parallel for
 for(int i=0;i<m;i++)Y[i]=cell.energy(X+i*n*D);
}
template<int D> void cubic(int n,int m,double*Z,double*T,double*Y){
 #pragma omp parallel for
 for(int row=0;row<m;row++){
   auto z=Z+row*D*n,y=Y+row*(1+n*D);fill_n(y,D*n+1,0.);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      double u[D];for(int a=0;a<D;a++)u[a]=z[i*D+a]-z[j*D+a];
      auto w=T+(i*n+j)*D*D*D;
      for(int a=0;a<D;a++){
        double v=0.;for(int b=0;b<D;b++)for(int c=0;c<D;c++)v+=w[(D*a+b)*D+c]*u[b]*u[c];
        y[0]+=v*u[a]/6;y[1+i*D+a]+=v/2;y[1+j*D+a]-=v/2;
      }
   }
 }
}
extern "C" void potential(int d,int n,int m,double b,double*x,double*y){(d==3?coul<3>:coul<2>)(n,m,b,x,y);}
extern "C" void chart(int d,int n,int m,double*z,double*t,double*y){(d==3?cubic<3>:cubic<2>)(n,m,z,t,y);}
// Zero-mean divergence control for singular 2D Gaussian integrals.
extern "C" void control(int n,int m,double*X,double*Y){
 Box<2> box(n);double cut=.53;
 #pragma omp parallel for
 for(int k=0;k<m;k++){
   auto y=Y+k*(1+2*n),x=X+k*2*n;fill_n(y,1+2*n,0.);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double d[2];double t=box.delta(x+2*i,x+2*j,d);if(t>=cut*cut)continue;
       double r=sqrt(t),s=1-r/cut;double w=s*s*s*s/r;
       y[0]+=w-4*s*s*s/cut;
       for(int a=0;a<2;a++){y[1+i*2+a]+=w*d[a];y[1+j*2+a]-=w*d[a];}
   }
 }
}
