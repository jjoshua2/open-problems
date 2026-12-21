#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
template<int D> void run(int n,int count,double L,const double*X,double*Y){
 const int stride=n*D+1;
 struct Edge{double w,a[D],g[D],da[D][D];};
 #pragma omp parallel for
 for(int b=0;b<count;b++){
   auto x=X+b*n*D;
   auto y=Y+2*stride*b;
   fill_n(y,2*stride,0.);
   vector<Edge> edges(n*n);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double dx[D];
    for(int k=0;k<D;k++){
     double t=x[D*i+k]-x[D*j+k];dx[k]=t-L*nearbyint(t/L);
    }
    auto &e=edges[n*i+j],&p=edges[n*j+i];
    int l=L<6.6?1:0;
    for(int q=-l;q<=l;q++)for(int a=-l;a<=l;a++)for(int c=(D==3?-l:0);c<=(D==3?l:0);c++){
     double t[3]={q*L,a*L,c*L},rr=0;
     for(int k=0;k<D;k++){t[k]+=dx[k];rr+=t[k]*t[k];}
     if(rr==0||rr>=3.3*3.3)continue;
     double r=sqrt(rr),z=min(1.,3.3-r),u=rr*sqrt(3.)/(2*M_PI),g=u*u*u*exp(3-3*u);
     double s=z*z*z*(10-15*z+6*z*z),w=g*s,dw=g*((6-6*u)*s/r-30*z*z*(1-z)*(1-z));
     e.w+=w;
     for(int k=0;k<D;k++){
      e.a[k]+=w*t[k]/r;e.g[k]+=dw*t[k]/r;
      for(int d=0;d<D;d++)e.da[k][d]+=(k==d?w/r:0)+(dw-w/r)*t[k]*t[d]/rr;
     }
    }
    p=e;for(int k=0;k<D;k++){p.a[k]*=-1;p.g[k]*=-1;}
   }
   for(int i=0;i<n;i++){
    double m=0,W=0,Z=0,S=0,T=0,A[D]={},B[D]={};
    for(int j=0;j<n;j++){
     auto &e=edges[i*n+j];m+=e.w;W+=e.w*e.w;Z+=e.w*e.w*e.w;
     for(int k=0;k<D;k++){S+=e.a[k]*e.a[k];T+=e.w*e.a[k]*e.a[k];A[k]+=e.a[k];B[k]+=e.w*e.a[k];}
    }
    y[0]+=m*m*m-3*m*W+2*Z;
    for(int k=0;k<D;k++){S-=A[k]*A[k];T-=A[k]*B[k];}
    y[stride]+=2*T-m*S;
    for(int j=0;j<n;j++)if(i!=j){
     auto &e=edges[i*n+j];double d0=3*(m*m-W)-6*m*e.w+6*e.w*e.w;
     double dw=-S,dv[D];
     for(int k=0;k<D;k++){
      dw+=2*e.a[k]*(e.a[k]-A[k]);
      dv[k]=2*((m-e.w)*A[k]-B[k]+(2*e.w-m)*e.a[k]);
     }
     for(int k=0;k<D;k++){
      double g0=d0*e.g[k],g1=dw*e.g[k];
      for(int t=0;t<D;t++)g1+=dv[t]*e.da[t][k];
      y[1+D*i+k]+=g0;y[1+D*j+k]-=g0;
      y[stride+1+D*i+k]+=g1;y[stride+1+D*j+k]-=g1;
     }
    }
   }
 }
}
extern "C" void shell(int d,int n,int count,double L,const double*x,double*y){
 (d==3?run<3>:run<2>)(n,count,L,x,y);
}
