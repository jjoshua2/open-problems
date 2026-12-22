// Transport angles through successive equivariant maps. Differentiate only the final scalar angles.
#include <cmath>
#include <algorithm>
#include <vector>
struct Link{int i,j;double a,b,c;};
struct Row{double u,v;};
static void calc(int n,const double*L,const double*q,int it,const double*t,const double*x,double*out){
 double X[256];std::copy_n(x,n*2,X);
 double det=L[0]*L[3]-L[1]*L[2],R[]={2.15,3.04,4.1,5.5};
 static thread_local std::vector<Link> edges[8];
 for(int l=0;l<it;l++){
   edges[l].clear();double change[256]={};
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double a=X[2*i]-X[2*j],b=X[2*i+1]-X[2*j+1];
       double k=nearbyint((L[3]*a-L[2]*b)/det),v=nearbyint((L[0]*b-L[1]*a)/det);
       a-=L[0]*k+L[2]*v;b-=L[1]*k+L[3]*v;
       double u=a*a+b*b;if(u>=5.5*5.5)continue;
       double w=0.,h=0.;
       for(int m=3;m>=0;m--){
          double g=1./(R[m]*R[m]),f=1.-u*g;if(f<=0)break;
          w+=t[4*l+m]*f*f*f;h-=6*t[4*l+m]*g*f*f;
       }
       change[2*i]+=a*w;change[2*j]-=a*w;change[2*i+1]+=b*w;change[2*j+1]-=b*w;
       edges[l].push_back({i,j,w+h*a*a,h*a*b,w+h*b*b});
   }
   for(int k=0;k<2*n;k++)X[k]+=change[k];
 }
 static thread_local Row g[128][128],h[128][128];
 for(int i=0;i<n;i++){
    out[i]=q[0]*X[2*i]+q[1]*X[2*i+1];
    std::fill_n(g[i],n,Row{0.,0.});g[i][i]={q[0],q[1]};
 }
 for(int l=it-1;l>=0;l--){
   for(int i=0;i<n;i++)std::copy_n(g[i],n,h[i]);
   for(auto e:edges[l]){
      int i=e.i,j=e.j;
      if(l==it-1){
          double p=e.a*q[0]+e.b*q[1],r=e.b*q[0]+e.c*q[1];
          g[i][i].u+=p;g[j][j].u+=p;g[i][j].u-=p;g[j][i].u-=p;
          g[i][i].v+=r;g[j][j].v+=r;g[i][j].v-=r;g[j][i].v-=r;
      }else for(int k=0;k<n;k++){
          double a=h[i][k].u-h[j][k].u,b=h[i][k].v-h[j][k].v;
          double p=e.a*a+e.b*b,r=e.b*a+e.c*b;
          g[i][k].u+=p;g[i][k].v+=r;g[j][k].u-=p;g[j][k].v-=r;
      }
   }
 }
 for(int i=0;i<n;i++)for(int k=0;k<n;k++){
    out[n+2*n*k+2*i]=g[i][k].u;out[n+2*n*k+2*i+1]=g[i][k].v;
 }
}
extern "C" void angles(int n,int ns,const double*L,const double*q,int it,const double*t,const double*x,double*out){
 #pragma omp parallel for
 for(int i=0;i<ns;i++)calc(n,L,q,it,t,x+i*2*n,out+i*n*(1+2*n));
}
