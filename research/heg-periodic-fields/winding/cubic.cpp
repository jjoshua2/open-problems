// Differentiate up to eight compact radial maps for a scalar spin angle in BCC54.
#include <algorithm>
#include <cmath>
#include <vector>
struct Edge{int i,j;double w,u,d[3];};
constexpr int n=54;
static void eval(double L,const double*q,int nt,const double*t,const double*x,double*out){
  double y[3*n];std::copy_n(x,3*n,y);
  static thread_local std::vector<Edge> es[8];
  constexpr double R[]={1.55,1.98,2.46,3.04};
  for(int l=0;l<nt;l++){
    es[l].clear();double dy[3*n]={};
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
      Edge e{i,j,0.,0.,{}};double r2=0.;
      for(int a=0;a<3;a++){
        double u=y[3*i+a]-y[3*j+a];u-=L*nearbyint(u/L);e.d[a]=u;r2+=u*u;
      }
      if(r2>=R[3]*R[3])continue;
      for(int m=3;m>=0;m--){
         double g=1./(R[m]*R[m]),f=1.-r2*g;if(f<=0)break;
         e.w+=t[4*l+m]*f*f*f;e.u-=6*t[4*l+m]*g*f*f;
      }
      for(int a=0;a<3;a++){double v=e.w*e.d[a];dy[3*i+a]+=v;dy[3*j+a]-=v;}
      es[l].push_back(e);
    }
    for(int i=0;i<3*n;i++)y[i]+=dy[i];
  }
  static thread_local double g[n][3][n],h[n][3][n];
  for(int i=0;i<n;i++){
     out[i]=0.;
     for(int a=0;a<3;a++){
       out[i]+=q[a]*y[3*i+a];std::fill_n(g[i][a],n,0.);g[i][a][i]=q[a];
     }
  }
  for(int l=nt-1;l>=0;l--){
    for(int i=0;i<n;i++)for(int a=0;a<3;a++)std::copy_n(g[i][a],n,h[i][a]);
    for(auto &e:es[l]){
       int i=e.i,j=e.j;
       #pragma omp simd
       for(int k=0;k<n;k++){
          double r=0.;
          for(int a=0;a<3;a++)r+=e.d[a]*(h[i][a][k]-h[j][a][k]);
          for(int a=0;a<3;a++){
            double u=e.w*(h[i][a][k]-h[j][a][k])+e.u*e.d[a]*r;
            g[i][a][k]+=u;g[j][a][k]-=u;
          }
       }
    }
  }
  for(int i=0;i<n;i++)for(int a=0;a<3;a++)for(int k=0;k<n;k++)out[n+k*3*n+3*i+a]=g[i][a][k];
}
extern "C" void angle3(int m,double L,const double*q,int nt,const double*t,const double*x,double*y){
 #pragma omp parallel for
 for(int i=0;i<m;i++)eval(L,q,nt,t,x+i*3*n,y+i*n*(1+3*n));
}
