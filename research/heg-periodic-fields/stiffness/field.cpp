// Smooth first-shell spin harmonics and structure factors on a balanced square.
#include <complex>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;
using C=complex<double>;
struct Edge{int j;double x,y,g,w,iv;C powers[4];};
constexpr int m[4]={1,2,4,6},shells[12]={1,2,4,5,8,9,10,13,16,17,18,20};
constexpr int F=20,B=11;
extern "C" void fields(int n,int samples,const double*X,double*Y,double*S){
 const int H=2*n+1;
 double L=sqrt(n*M_PI),k=2*M_PI/L;
 #pragma omp parallel for
 for(int row=0;row<samples;row++){
  auto x=X+2*n*row;
  auto y=Y+row*F*H;fill_n(y,F*H,0.);
  auto s=S+row*2*(B*B+1);fill_n(s,2*(B*B+1),0.);
  vector<Edge> edges(n);
  for(int i=0;i<n;i++){
   int count=0;
   C A[4]={};
   for(int j=0;j<n;j++)if(i!=j){
    double dx=x[2*j]-x[2*i],dy=x[2*j+1]-x[2*i+1];
    dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
    double q=dx*dx+dy*dy;
    if(q>=3.3*3.3||q==0)continue;
    double r=sqrt(q),u=q*sqrt(3.)/(2*M_PI),t=min(3.3-r,1.);
    double f=((i<n/2)==(j<n/2)?1.:-1.)*u*u*u*exp(3-3*u),cut=t*t*t*(10-15*t+6*t*t);
    double g=f*((6-6*u)*cut/r-30*t*t*(1-t)*(1-t));
    auto &e=edges[count++];e.j=j;e.x=dx/r;e.y=dy/r;e.g=g;e.w=f*cut;e.iv=1/r;
    C z(e.x,e.y);e.powers[0]=z;e.powers[1]=z*z;e.powers[2]=z*z*z*z;e.powers[3]=e.powers[2]*e.powers[1];
    for(int l=0;l<4;l++)A[l]+=e.w*e.powers[l];
    y[4*H]+=e.w*e.w;
   }
   for(int l=0;l<4;l++)y[l*H]+=norm(A[l]);
   for(int j=0;j<count;j++){
    auto &e=edges[j];
    for(int l=0;l<=4;l++){
     auto p=y+l*H;
     C a=l<4?e.powers[l]*conj(A[l]):C(e.w,0);
     double r=2*e.g*real(a),t=l<4?-2*m[l]*e.w*e.iv*imag(a):0;
     double v=r*e.x-t*e.y,w=r*e.y+t*e.x;
     p[2*i+1]-=v;p[2*i+2]-=w;p[2*e.j+1]+=v;p[2*e.j+2]+=w;
    }
   }
  }
  C t[116][2][2*B+1];
  for(int j=0;j<n;j++)for(int l=0;l<2;l++){
   C* a=t[j][l]+B;a[0]=1.;a[1]=polar(1.,k*x[2*j+l]);a[-1]=conj(a[1]);
   for(int h=2;h<=B;h++){a[h]=a[h-1]*a[1];a[-h]=conj(a[h]);}
  }
  for(int a=0;a<=B;a++)for(int b=a?-B:1;b<=B;b++){
   int h=a*a+b*b;if(h>B*B)continue;
   C R=0,D=0,Z[116];
   for(int i=0;i<n;i++){
    Z[i]=t[i][0][a+B]*t[i][1][b+B];
    R+=i<n/2?Z[i]:-Z[i];D+=Z[i];
   }
   s[2*h]+=norm(R)/n;s[2*h+1]+=norm(D)/n;
   for(int l=0;l<15;l++){
    if(h!=shells[l%12])continue;
    auto p=y+(l+5)*H;
    C v=l<12?R:D;p[0]+=norm(v)/n;
    for(int j=0;j<n;j++){
     double g=-2*k/n*imag(Z[j]*conj(v))*((l<12&&j>=n/2)?-1.:1.);
     p[2*j+1]+=g*a;p[2*j+2]+=g*b;
    }
   }
  }
 }
}
