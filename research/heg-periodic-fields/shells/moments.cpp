// Centered stars with all distinct particle labels. Sum images before contractions.
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
constexpr int F=13;
template<int D> struct Edge{
 int j; double s,w,g[D],b[D],db[D][D],T[D*D],dT[D*D][D];
};
template<int D> void run(int n,int count,double L,double radius,double rc,double width,const double*X,double*Y){
 const int H=n*D+1;const double norm=sqrt(double(D)/(D-1));
 const int l=L<2*rc?1:0; // rc <= L
 #pragma omp parallel for
 for(int sample=0;sample<count;sample++){
  auto x=X+sample*n*D;
  double*y=Y+sample*F*H;fill_n(y,F*H,0.);
  vector<Edge<D>> edges(n);
  for(int i=0;i<n;i++){
   int ne=0;
   for(int j=0;j<n;j++)if(i!=j){
    double dx[D],r0=0;
    for(int k=0;k<D;k++){double t=x[D*i+k]-x[D*j+k];dx[k]=t-L*nearbyint(t/L);r0+=dx[k]*dx[k];}
    if(r0>=rc*rc)continue;
    auto&e=edges[ne++];e={};e.j=j;e.s=(i<n/2)==(j<n/2)?1.:-1.;
    for(int a=-l;a<=l;a++)for(int c=-l;c<=l;c++)for(int h=(D==3?-l:0);h<=(D==3?l:0);h++){
     double t[3]={a*L,c*L,h*L},rr=0;
     for(int k=0;k<D;k++){t[k]+=dx[k];rr+=t[k]*t[k];}
     if(rr>=rc*rc||rr==0)continue;
     double r=sqrt(rr),u=rr/(radius*radius),z=min(1.,(rc-r)/width),f=u*u*u*exp(3-3*u);
     double cut=z*z*z*(10-15*z+6*z*z),w=f*cut,dw=f*((6-6*u)*cut/r-30*z*z*(1-z)*(1-z)/width);
     e.w+=w;
     for(int k=0;k<D;k++)t[k]/=r;
     for(int k=0;k<D;k++){
      e.g[k]+=dw*t[k];e.b[k]+=w*t[k];
      for(int d=0;d<D;d++){
       e.db[k][d]+=(k==d?w/r:0)+(dw-w/r)*t[k]*t[d];
       int m=k*D+d;double P=norm*(t[k]*t[d]-(d==k?1./D:0));e.T[m]+=w*P;
       for(int a=0;a<D;a++)e.dT[m][a]+=dw*t[a]*P+norm*w/r*((k==a?t[d]:0)+(d==a?t[k]:0)-2*t[k]*t[d]*t[a]);
      }
     }
    }
   }
   // 0-2 charge, 3-5 fully signed, 6 spectator signed, 7,8 fourth-degree.
   // 9 P (diagonal contraction), 10,11 signed pair only, 12 P ignoring vector cancellation.
   for(int mode=0;mode<F;mode++){
    int m=mode<6?mode%3:mode==7||mode==12?0:mode==11?2:1;
    int len=m==0?1:m==1?D:D*D;
    bool xs=(mode>=3&&mode<=5)||mode==10||mode==11,ws=(mode>=3&&mode<=6);
    double *o=y+H*mode,M=0,W=0,S=0,V=0,U=0,A[D*D]={},B[D*D]={},C[D*D]={};
    for(int j=0;j<ne;j++){
     auto&e=edges[j];double w=e.w*(ws?e.s:1),p=xs?e.s:1;
     M+=w;W+=w*w;
     for(int k=0;k<len;k++){
      double v=p*(m==0?e.w:m==1?e.b[k]:e.T[k]);
      A[k]+=v;B[k]+=w*v;C[k]+=w*w*v;
      S+=v*v;V+=v*v*w;U+=v*v*w*w;
     }
    }
    double aa=-S,ab=-V,ac=-U,bb=-U;
    for(int k=0;k<len;k++){aa+=A[k]*A[k];ab+=A[k]*B[k];ac+=A[k]*C[k];bb+=B[k]*B[k];}
    bool high=mode==7||mode==8, diag=mode==9||mode==12;
    o[0]+=diag?M*S-2*V:high?(M*M-W)*aa-4*M*ab+4*ac+2*bb:M*aa-2*ab;
    for(int j=0;j<ne;j++){
     auto&e=edges[j];double w=e.w*(ws?e.s:1),p=xs?e.s:1;
     double g[D]={},dw=diag?S:high?2*((M-w)*aa-2*ab):aa;
     for(int k=0;k<len;k++){
      double v=p*(m==0?e.w:m==1?e.b[k]:e.T[k]);
      double a=A[k]-v,b=B[k]-w*v,c=C[k]-w*w*v;
      if(diag)dw-=2*v*v;
      else if(high)dw+=4*v*(b+(2*w-M)*a);
      else dw-=2*v*a;
      double dv=2*p*(diag?(M-2*w)*v:high?((M-w)*(M-w)-W+w*w)*a-2*(M-w)*b+2*c:(M-w)*a-b);
      for(int d=0;d<D;d++)g[d]+=dv*(m==0?e.g[d]:m==1?e.db[k][d]:e.dT[k][d]);
     }
     for(int d=0;d<D;d++){
      double u=g[d]+(ws?e.s:1)*dw*e.g[d];
      o[1+D*i+d]+=u;o[1+D*e.j+d]-=u;
     }
    }
   }
  }
 }
}
extern "C" void moments(int d,int n,int count,double L,double a,double rc,double h,const double*X,double*Y){
 (d==3?run<3>:run<2>)(n,count,L,a,rc,h,X,Y);
}
