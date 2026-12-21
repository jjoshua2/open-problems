// Three rank-one polynomial components and a fixed pair basis. Coordinates scaled by rs.
#include "../lattice/periodic.h"
template<int D> void component(int n,double L,bool tri,const double*x,double*y,double R,int power,bool pairs){
 const int h=n*D+1;
 double S[128][2][D]={};
 struct Edge{int i,j;double u[D],w[2],q[2];};
 Edge e[8192];int count=0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   double v[D];for(int a=0;a<D;a++)v[a]=x[D*i+a]-x[D*j+a];
   if(tri)Box<2>::frac(v[0],v[1]);
   for(double&a:v)a-=L*nearbyint(a/L);
   if(tri)Box<2>::cart(v[0],v[1]);
   double t=0;for(double&a:v){a/=R;t+=a*a;}
   if(t>=1)continue;
   auto&b=e[count++];b.i=i;b.j=j;copy_n(v,D,b.u);
   double p=1.;for(int a=0;a<power-1;a++)p*=1-t;
   double w=p*(1-t),q=-power*p;
   for(int k=0;k<(pairs?5:2);k++){
     if(k<2){
       b.w[k]=w;b.q[k]=q;
       for(int a=0;a<D;a++){S[i][k][a]+=w*v[a];S[j][k][a]-=w*v[a];}
     }
     if(pairs)for(int s=0;s<2;s++){
       auto u=y+(5*s+k)*h;double sig=s&&(i<n/2)!=(j<n/2)?-1.:1.;
       u[0]+=w*sig;for(int a=0;a<D;a++){double z=2*sig*q*v[a]/R;u[1+i*D+a]+=z;u[1+j*D+a]-=z;}
     }
     q=q*(t-.42)+w;w*=t-.42;
   }
 }
 y+=pairs?10*h:0;
 for(int l=0;l<count;l++){
   auto&b=e[l];int i=b.i,j=b.j;
   double U[2][D],z[2]={};
   for(int k=0;k<2;k++)for(int a=0;a<D;a++){
      U[k][a]=S[i][k][a]-S[j][k][a]-2*b.w[k]*b.u[a];z[k]+=U[k][a]*b.u[a];
   }
   for(int k=0;k<2;k++)for(int m=0;m<=k;m++){
      auto u=y+(k+m)*h;u[0]+=b.w[k]*z[m];
      for(int a=0;a<D;a++){
         double t=(b.w[k]*U[m][a]+b.w[m]*U[k][a]+2*(b.q[k]*z[m]+b.q[m]*z[k])*b.u[a])/R;
         u[1+i*D+a]+=t;u[1+j*D+a]-=t;
      }
   }
 }
}
extern "C" void radial(int d,int n,int tri,int rows,const double*x,int count,const double* configs,double*y){
 if(n<2||n>128)return;
 const int h=n*d+1,l=h*(10+3*count);
 double L=tri?sqrt(2*n*pi/root3):pow(n*(d==3?4*pi/3:pi),1./d);
 #pragma omp parallel for
 for(int j=0;j<rows;j++){
    double*z=y+l*j;fill_n(z,l,0.);
    for(int k=0;k<count;k++)(d==3?component<3>:component<2>)(n,L,tri,x+j*(h-1),z+(k?10+3*k:0)*h,configs[2*k],int(configs[2*k+1]),!k);
 }
}
