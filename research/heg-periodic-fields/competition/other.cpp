#include <vector>
#include <algorithm>
#include <cmath>
// [sum_{i<j} w, sum w^2, ordered caging, q4]. Derivatives in scaled coordinates.
template<int D>void eval(int n,double k,const double*x,double*z){
    struct Edge{double h[D],J[D][D],w;int i,j;};
    static thread_local std::vector<Edge> E;E.clear();
    const int stride=1+n*D;
    double S[128][D]={},c[128]={},s[128][D],co[128][D],d[128]={};
    std::fill_n(z,4*stride,0.);
    for(int i=0;i<n;i++)for(int a=0;a<D;a++){s[i][a]=sin(k*x[D*i+a]);co[i][a]=cos(k*x[D*i+a]);}
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       E.emplace_back();auto&e=E.back();e.i=i;e.j=j;
       double u[D],b[D],t=.09;
       for(int a=0;a<D;a++){
          double h=s[i][a]*co[j][a]-s[j][a]*co[i][a],g=co[i][a]*co[j][a]+s[i][a]*s[j][a],v=1-g;
          double l=1+v/3+2*v*v/15;
          u[a]=h*l/k;b[a]=g*l+h*h*(1./3+4*v/15);t+=2*v*(1+v/6+2*v*v/45)/(k*k);
       }
       double r=sqrt(t),h=1/(1+2.5*r),p=12.25*h*h/r,q=-p*(5*h/r+1/t);
       e.w=0.;
       for(int a=0;a<D;a++){
           double v=e.h[a]=p*u[a];S[i][a]+=v;S[j][a]-=v;e.w+=v*v;
           for(int l=0;l<D;l++)e.J[a][l]=q*u[a]*u[l]+(a==l?b[a]*p:0.);
       }
       c[i]+=e.w;c[j]+=e.w;z[0]+=e.w;z[stride]+=e.w*e.w;
    }
    z[stride*2]=-2*z[stride];
    for(int i=0;i<n;i++){
       for(int a=0;a<D;a++)d[i]+=S[i][a]*S[i][a];
       z[2*stride]+=c[i]*c[i];z[3*stride]+=d[i]*d[i];
    }
    for(auto&e:E){
       int i=e.i,j=e.j;
       for(int a=0;a<D;a++){
           double v=0,w=0;
           for(int l=0;l<D;l++){
               v+=2*e.h[l]*e.J[l][a];
               w+=4*e.J[l][a]*(d[i]*S[i][l]-d[j]*S[j][l]);
           }
           double grad[]={v,2*e.w*v,2*(c[i]+c[j]-2*e.w)*v,w};
           for(int l=0;l<4;l++){z[l*stride+1+i*D+a]+=grad[l];z[l*stride+1+j*D+a]-=grad[l];}
       }
    }
}
extern "C" void other(int n,int d,int m,double k,const double*x,double*z){
 #pragma omp parallel for
 for(int i=0;i<m;i++)(d==2?eval<2>:eval<3>)(n,k,x+n*d*i,z+4*(1+n*d)*i);
}
