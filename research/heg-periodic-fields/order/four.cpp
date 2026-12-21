// Three directed neighbors of a common center. No coincident labels in the cubic.
#include <complex>
#include <algorithm>
#include <vector>
#include <cmath>
using namespace std;
using C=complex<double>;
inline double dot(C x,C y){return real(x*conj(y));}
struct Edge {int j; double x,y,w,g,iv;C z;};
extern "C" void four(int n,int count,const double*X,double*Y){
 const double L=sqrt(n*M_PI);const int H=2*n+1;
 #pragma omp parallel for
 for(int b=0;b<count;b++){
  auto x=X+2*n*b;auto y=Y+10*H*b;fill_n(y,10*H,0.);
  vector<Edge> edges(n);
  for(int i=0;i<n;i++){
   int ne=0;
   for(int j=0;j<n;j++)if(i!=j){
    double dx=x[2*j]-x[2*i],dy=x[2*j+1]-x[2*i+1];
    dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
    double q=dx*dx+dy*dy;
    if(q>=3.3*3.3||q==0)continue;
    double r=sqrt(q),u=q*sqrt(3.)/(2*M_PI),t=min(3.3-r,1.);
    double f=u*u*u*exp(3-3*u),cut=t*t*t*(10-15*t+6*t*t);
    double g=f*((6-6*u)*cut/r-30*t*t*(1-t)*(1-t));
    edges[ne++]={j,dx/r,dy/r,f*cut,g,1/r,C(dx/r,dy/r)};
   }
   for(int spin=0;spin<2;spin++){
    double M=0,W=0,Z=0;
    C A[3]={},B[3]={};
    for(int k=0;k<ne;k++){
     auto &e=edges[k];double v=(spin&&((i<n/2)!=(e.j<n/2)))?-e.w:e.w;
     M+=v;W+=v*v;Z+=v*v*v;
     C z=1.;
     for(int l=0;l<3;l++){A[l]+=v*z;B[l]+=v*v*z;z*=e.z;}
    }
    for(int l=0;l<3;l++){
     double *o=y+H*(spin*5+l);
     double S=norm(A[l])-W;
     o[0]+=M*S-2*dot(A[l],B[l])+2*Z;
     double *p=l?o+H*2:nullptr;
     if(l)p[0]+=S;
     for(int k=0;k<ne;k++){
      auto &e=edges[k];double sign=(spin&&((i<n/2)!=(e.j<n/2)))?-1.:1.;
      double v=e.w*sign;
      C z=l==0?C(1.):l==1?e.z:e.z*e.z;
      C dz=C(0,l)*z;
      double ds=2*(dot(z,A[l])-v),dt=2*v*dot(dz,A[l]);
      double dw=S+M*ds-2*(dot(z,B[l])+2*v*dot(z,A[l]))+6*v*v;
      double da=M*dt-2*(v*dot(dz,B[l])+v*v*dot(dz,A[l]));
      auto update=[&](double*t,double a,double d){
       double rad=a*e.g*sign,ang=d*e.iv;
       double h=rad*e.x-ang*e.y,j=rad*e.y+ang*e.x;
       t[1+2*i]-=h;t[2+2*i]-=j;t[1+2*e.j]+=h;t[2+2*e.j]+=j;
      };
      update(o,dw,da);if(l)update(p,ds,dt);
     }
    }
   }
  }
 }
}
