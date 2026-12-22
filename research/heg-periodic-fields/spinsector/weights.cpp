#include <vector>
#include <algorithm>
#include <cmath>
constexpr int L=6;
template<int D>void features(int n,double k,const double*x,double*z){
 struct Edge{int i,j;double w[L],v[D][L];};
 static thread_local std::vector<Edge> E;E.clear();
 double c[128][L]={},s[128][D],co[128][D];
 int h=n*D+1;std::fill_n(z,L*3*h,0.);
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){s[i][a]=sin(k*x[D*i+a]);co[i][a]=cos(k*x[D*i+a]);}
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    E.emplace_back();auto&e=E.back();e.i=i;e.j=j;
    double u[D],b[D],t=.09,U=0;
    for(int a=0;a<D;a++){
      double h=s[i][a]*co[j][a]-s[j][a]*co[i][a],g=co[i][a]*co[j][a]+s[i][a]*s[j][a],v=1-g;
      double l=1+v/3+2*v*v/15;
      u[a]=h*l/k;b[a]=g*l+h*h*(1./3+4*v/15);t+=2*v*(1+v/6+2*v*v/45)/(k*k);
      U+=u[a]*u[a];
    }
    double r=sqrt(t),f=1/(1+2.5*r),p=12.25*f*f/r,q=-p*(5*f/r+1/t),w=p*p*U,A=sqrt(w+1.e-14),B=sqrt(A);
    double a[L]={A-1.e-7,A*B-3.16227766016838e-11,w,w*A,w*w,exp(-((t-.09)/2.25))};
    double v[L]={.5/A,.75/B,1.,A+.5*w/A,2*w,0.};
    for(int l=0;l<L;l++){
       e.w[l]=a[l];c[i][l]+=a[l];c[j][l]+=a[l];z[h*3*l]+=a[l];z[h*(3*l+1)]+=a[l]*a[l];
       for(int m=0;m<D;m++)e.v[m][l]=l==5?-2/2.25*u[m]*a[l]:2*v[l]*u[m]*p*(p*b[m]+U*q);
    }
 }
 for(int l=0;l<L;l++){
    double v=-2*z[h*(3*l+1)];for(int i=0;i<n;i++)v+=c[i][l]*c[i][l];z[h*(3*l+2)]=v;
 }
 for(auto&e:E)for(int l=0;l<L;l++){
    double g[]={1,2*e.w[l],2*(c[e.i][l]+c[e.j][l]-2*e.w[l])};
    for(int d=0;d<3;d++)for(int m=0;m<D;m++){
       double u=e.v[m][l]*g[d];double *a=z+(3*l+d)*h+1+m;
       a[e.i*D]+=u;a[e.j*D]-=u;
    }
 }
}
extern "C" void weights(int n,int d,int m,double k,const double*x,double*z){
 #pragma omp parallel for
 for(int i=0;i<m;i++)(d==2?features<2>:features<3>)(n,k,x+n*d*i,z+3*L*(1+n*d)*i);
}
