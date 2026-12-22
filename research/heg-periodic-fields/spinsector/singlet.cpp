// Singlet projector of a product of real spinors. Integrate one quaternion coordinate analytically.
// Output norms omit common Haar radial moment. D is the sparse gradient of each spin angle.
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>
using C=std::complex<double>;
struct Edge{int i,j;double a,b;};
static void singleton(int n,const double*L,const double*q,const double*t,const double*x,
                      int num,const double*grid,double*out){
 double det=L[0]*L[3]-L[1]*L[2],D[128][2]={},s[128],c[128],d[128]={};
 double R[]={0,2.15,3.04,4.1,5.5},r[128];
 static thread_local std::vector<Edge> edges;edges.clear();
 for(int i=0;i<n;i++){
    r[i]=q[0]*x[2*i]+q[1]*x[2*i+1];D[i][0]=q[0];D[i][1]=q[1];
    for(int j=0;j<i;j++){
       double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
       double k=nearbyint((L[3]*a-L[2]*b)/det),v=nearbyint((L[0]*b-L[1]*a)/det);
       a-=L[0]*k+L[2]*v;b-=L[1]*k+L[3]*v;
       double u=a*a+b*b;if(u>=5.5*5.5)continue;
       double h=q[0]*a+q[1]*b,w=0.,l=0.;
       for(int m=4;m>=1;m--){
          double g=1./(R[m]*R[m]),f=1.-u*g;if(f<=0)break;
          w+=t[m]*f*f*f;l-=6*h*t[m]*g*f*f;
       }
       r[i]+=h*w;r[j]-=h*w;
       double p=q[0]*w+a*l,z=q[1]*w+b*l;
       d[i]+=p*p+z*z;d[j]+=p*p+z*z;
       D[i][0]+=p;D[i][1]+=z;D[j][0]+=p;D[j][1]+=z;
       if(p!=0.||z!=0.)edges.push_back({i,j,-p,-z});
    }
 }
 double trace=0.;
 for(int i=0;i<n;i++){
    c[i]=cos(r[i]);s[i]=sin(r[i]);d[i]+=D[i][0]*D[i][0]+D[i][1]*D[i][1];trace+=d[i];
 }
 double norm=0.,deriv=0.,beta=1./(n+1);
 for(int l=0;l<num;l++){
    double a=grid[4*l],b=grid[4*l+1],z=grid[4*l+2],w=grid[4*l+3];
    C prod(w),B[128],F[128],J[128][2],G[128][2],h=0.;
    for(int i=0;i<n;i++){
        double y=b*s[i]+z*c[i],k=b*c[i]-z*s[i];
        prod*=C(a,y);B[i]=C(a,-y)*(1./(a*a+y*y));F[i]=k*B[i];
        h+=B[i]*B[i]*d[i]*(1+beta);
        for(int j=0;j<2;j++){J[i][j]=B[i]*D[i][j];G[i][j]=F[i]*D[i][j];}
    }
    for(auto&e:edges){
        int i=e.i,j=e.j;
        J[i][0]+=B[j]*e.a;J[i][1]+=B[j]*e.b;J[j][0]+=B[i]*e.a;J[j][1]+=B[i]*e.b;
        G[i][0]+=F[j]*e.a;G[i][1]+=F[j]*e.b;G[j][0]+=F[i]*e.a;G[j][1]+=F[i]*e.b;
    }
    for(int i=0;i<n;i++)for(int j=0;j<2;j++)h-=beta*J[i][j]*J[i][j]+G[i][j]*G[i][j];
    norm+=prod.real();deriv+=real(prod*h);
 }
 out[0]=norm;out[1]=deriv/4;
 out[2]=.25*n/(n-1)*(trace-q[0]*q[0]-q[1]*q[1]);
}
extern "C" void singles(int n,int ns,const double*L,const double*q,const double*t,const double*x,int num,const double*grid,double*out){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<ns;i++)singleton(n,L,q,t,x+i*2*n,num,grid,out+i*3);
}
