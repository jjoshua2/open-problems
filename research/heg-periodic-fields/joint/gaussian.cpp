// Smooth squared-distance proxy on a square or cubic torus. Derivatives in scaled coordinates.
#include "../lattice/periodic.h"
template<int D> void gauss(const double*x,int n,double k,double sig,double center,double bend,double *y){
   int h=1+D*n;
   struct Edge{int i,j;double s[D],d[D],f;};
   static thread_local vector<Edge> edges;edges.clear();
   double G[128][D]={},F[128]={},q[128]={},spin[128][D]={};
   fill_n(y,3*h,0.);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       Edge e;e.i=i;e.j=j;double t=0.;
       for(int a=0;a<D;a++){
         double th=k*(x[i*D+a]-x[j*D+a]),c=cos(th),v=1-c,b=sin(th),w=1+v/3+2*v*v/15;
         t+=v*(1+v/6+2*v*v/45);e.s[a]=b*w/k;e.d[a]=c*w+b*b*(1./3+4*v/15);
       }
       e.f=exp(-2*t/(k*k*sig*sig));edges.push_back(e);double s=(i<n/2)==(j<n/2)?1.:-1.;
       for(int a=0;a<D;a++){
          double z=e.s[a]*e.f;G[i][a]+=z;G[j][a]-=z;spin[i][a]+=z*s;spin[j][a]-=z*s;
          F[i]-=z*z;F[j]-=z*z;
       }
   }
   for(int i=0;i<n;i++){
       y[h]+=F[i];
       for(int a=0;a<D;a++){F[i]+=sq(G[i][a]);y[h]+=sq(spin[i][a]);}
       y[0]+=F[i];q[i]=1/hypot(1.,bend*(F[i]-center));y[2*h]+=asinh(bend*(F[i]-center))/bend;
   }
   for(auto&e:edges){
      int i=e.i,j=e.j;double sg=(i<n/2)==(j<n/2)?1.:-1.;
      double A[3][D],dot[3]={};
      for(int a=0;a<D;a++){
         double z=e.s[a]*e.f;
         A[0][a]=G[i][a]-G[j][a]-2*z;
         A[1][a]=sg*(spin[i][a]-spin[j][a])-2*z;
         A[2][a]=q[i]*(G[i][a]-z)-q[j]*(G[j][a]+z);
         for(int b=0;b<3;b++)dot[b]+=A[b][a]*e.s[a];
      }
      for(int b=0;b<3;b++)for(int a=0;a<D;a++){
         double z=2*e.f*(A[b][a]*e.d[a]-2*dot[b]*e.s[a]/(sig*sig));
         y[b*h+1+i*D+a]+=z;y[b*h+1+j*D+a]-=z;
      }
   }
}
extern "C" void gaussian(int d,int n,int m,double sig,double center,double bend,const double*x,double*y){
   double k=2*pi/pow(n*(d==2?pi:4*pi/3),1./d);
   #pragma omp parallel for
   for(int i=0;i<m;i++)(d==2?gauss<2>:gauss<3>)(x+d*n*i,n,k,sig,center,bend,y+3*(1+d*n)*i);
}
