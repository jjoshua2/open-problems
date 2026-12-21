// Site-centred, distinct-label correlation of smooth even bond harmonics.
#include <cmath>
#include <algorithm>
#include <vector>
#include <complex>
using namespace std;
using C=complex<double>;
constexpr int B=20,F=12+2*B;
inline double dot(C a,C b){return a.real()*b.real()+a.imag()*b.imag();}
extern "C" void spatial(int n,int samples,const double*X,double*Y){
 const double L=sqrt(n*M_PI),inv=1./(36*n);
 #pragma omp parallel for
 for(int b=0;b<samples;b++){
  auto x=X+2*n*b;auto res=Y+b*(3*F+3);
  fill_n(res,3*F+3,0.);
  vector<vector<int>> adj(n); vector<double> rad(n*n),shared(n*n);
  vector<C> pairval(n*n*3),a(n*3);
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1];
    dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
    double r2=dx*dx+dy*dy,r=sqrt(r2);
    rad[i*n+j]=r;
    if(r>=3.3)continue;
    adj[i].push_back(j);adj[j].push_back(i);
    double t=min(1.,3.3-r),u=r2*sqrt(3.)/(2*M_PI);
    C z=C(dx,dy)*C(dx,dy)*(sqrt(3.)/(2*M_PI));
    double h=exp(3.-3*u)*t*t*t*(10-15*t+6*t*t);
    C v=h*u*u*z;
    C vals[3]={v,(i<n/2)==(j<n/2)?v:-v,h*z*z*z};
    for(int m=0;m<3;m++){
     pairval[(m*n+i)*n+j]=pairval[(m*n+j)*n+i]=vals[m];
     a[m*n+i]+=vals[m];a[m*n+j]+=vals[m];
    }
  }
  C sums[3]={};
  for(int m=0;m<3;m++){
    auto p=pairval.data()+m*n*n;auto A=a.data()+m*n;
    auto f=res+m*F;
    fill(shared.begin(),shared.end(),0.);
    for(int k=0;k<n;k++){
      sums[m]+=A[k];f[0]+=norm(A[k])*inv;
      for(int i:adj[k])for(int j:adj[k])if(i>j)shared[i*n+j]+=dot(p[k*n+i],p[k*n+j]);
    }
    f[1]=norm(sums[m])*inv;f[2]=real(sums[m]*sums[m])*inv;f[3]=f[1]*f[1];
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      int id=i*n+j;double r=rad[id];
      double raw=2*inv*dot(A[i],A[j]);
      double dis=2*inv*(dot(A[i]-p[id],A[j]-p[id])-shared[id]);
      f[4]+=dis;
      f[5+(r>=3.3)+(r>=4.5)+(r>=6.6)]+=dis;
      if(r>=.4*L && r<.5*L){f[9]+=dis;f[10]+=2*inv;}
      if(r>=6.6)f[11]+=2*inv;
      int bin=min(B-1,int(2*r));
      f[12+bin]+=dis;f[12+B+bin]+=raw;
    }
  }
  for(int m=0;m<3;m++)res[3*F+m]=dot(sums[m],sums[(m+1)%3])*inv;
 }
}
