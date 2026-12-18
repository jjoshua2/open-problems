// Smooth torus distances through sixth order and their consistent gradient fields.
// Output for each width: two pairs, vector pp, aa, pa, and traceless tensor pp, aa, pa.
#include <cmath>
#include <algorithm>
using namespace std;
constexpr int M=116;
template<int D> void modes(int n,int u,double k,const double*x,double*out,int order,int nw,double *width,int ranks){
 const int stride=n*D+1;
 for(int i=0;i<n;i++){
  double t[M]={},s[M][D],c[M][D];int spin[M];
  for(int j=0;j<n;j++)if(j!=i){
   spin[j]=(j<u)!=(i<u);
   for(int a=0;a<D;a++){
    double z=k*(x[i*D+a]-x[j*D+a]),sn=sin(z),cs=cos(z),v=1-cs;
    double A=order>=4?1./6:0,B=order>=6?2./45:0;
    double d=1+2*A*v+3*B*v*v,dd=2*A+6*B*v;
    t[j]+=v*(1+v*(A+B*v))/(k*k);
    s[j][a]=sn*d/k;c[j][a]=cs*d+sn*sn*dd;
   }
  }
  int base=0;
  for(int l=0;l<nw;l++){
   double g[M],b=1/(width[l]*width[l]);
   for(int j=0;j<n;j++)if(j!=i){
    g[j]=exp(-b*t[j]);
    if(j<i){
     double *o=out+(base+spin[j])*stride;*o+=g[j];
     for(int a=0;a<D;a++){double v=-b*s[j][a]*g[j];o[1+i*D+a]+=v;o[1+j*D+a]-=v;}
    }
   }
   base+=2;
   for(int r=1;r<=ranks;r++){
    double val[M][D*D],sum[2][D*D]={};int m=r==2?D*D:D;
    for(int j=0;j<n;j++)if(j!=i){
     double *v=val[j];
     if(r==1)for(int a=0;a<D;a++)v[a]=s[j][a]*g[j];
     else {
      double z=0;for(int a=0;a<D;a++)z+=s[j][a]*s[j][a]/D;
      for(int a=0;a<D;a++)for(int b=0;b<D;b++)v[a*D+b]=g[j]*(s[j][a]*s[j][b]-(a==b?z:0));
     }
     for(int a=0;a<m;a++)sum[spin[j]][a]+=v[a];
    }
    for(int j=0;j<n;j++)if(j!=i)for(int cross=0;cross<=(n!=u);cross++){
     int ch=spin[j];double *o=out+(base+(cross?2:ch))*stride;
     double v[D*D],dot=0;
     for(int a=0;a<m;a++){v[a]=sum[ch^cross][a]-(cross?0:val[j][a]);dot+=v[a]*val[j][a];}
     *o+=dot;
     for(int a=0;a<D;a++){
      double z=0;
      if(r==1)z=v[a];else for(int j2=0;j2<D;j2++)z+=2*v[a*D+j2]*s[j][j2];
      double h=2*(g[j]*c[j][a]*z-b*s[j][a]*dot);
      o[1+i*D+a]+=h;o[1+j*D+a]-=h;
     }
    }
    base+=3;
   }
  }
 }
}
extern "C" void batch(int d,int n,int u,double L,int count,double*x,double*out,int order,int nw,double*w,int ranks){
 #pragma omp parallel for
 for(int i=0;i<count;i++){
  (d==3?modes<3>:modes<2>)(n,u,2*M_PI/L,x+i*n*d,out+i*nw*(2+3*ranks)*(1+n*d),order,nw,w,ranks);
 }
}
