#include <algorithm>
#include <vector>
#include <array>
#include <cmath>
#include <complex>
using namespace std;
using C=complex<double>;
constexpr int stride=94;
struct Site{int j;double x,y,r,a;};
extern "C" void ring(int n,int samples,const double*X,double*Y){
 const double L=sqrt(n*M_PI);
 #pragma omp parallel for
 for(int b=0;b<samples;b++){
  auto x=X+2*n*b;auto res=Y+b*stride;
  fill_n(res,stride,0.);
  vector<Site> v(n);
  vector<C> dirs(n);
  vector<double> mask(n);
  for(int i=0;i<n;i++){
    for(int j=0;j<n;j++){
     double dx=x[2*j]-x[2*i],dy=x[2*j+1]-x[2*i+1];
     dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
     v[j]={j,dx,dy,(i==j?1e6:dx*dx+dy*dy),0.};
    }
    partial_sort(v.begin(),v.begin()+7,v.end(),[](Site a,Site b){return a.r<b.r;});
    double ratio=v[5].r/v[6].r;
    for(int j=0;j<6;j++)v[j].a=atan2(v[j].y,v[j].x);
    sort(v.begin(),v.begin()+6,[](Site a,Site b){return a.a<b.a;});
    int p=0,code=0,same[6];C q=0,hex=0,q0=0,axis=0;
    for(int j=0;j<6;j++){
     auto &t=v[j];int u=(i<n/2)==(t.j<n/2);
     C z=C(t.x,t.y)*C(t.x,t.y)/t.r;
     q0+=z;q+=(2.*u-1.)*z;hex+=z*z*z;
     if(u){same[p++]=j;code|=1<<j;axis+=z;}
    }
    res[30+code]++;
    int aa=0;for(int j=0;j<6;j++)if((code>>j&1)&&(code>>((j+1)%6)&1))aa++;
    int gap=p==2?min(same[1]-same[0],6-same[1]+same[0]):0;
    bool cage=norm(hex)>9;  // |mean| > 0.5
    res[p]++;
    res[7]+=aa;
    res[8]+=norm(q);res[9]+=norm(q0);
    res[10]+=real(q*q*q*conj(hex))/6;
    res[11]+=cage;
    res[12]+=cage && p==2;
    if(gap){
     res[12+gap]++;res[15+gap]+=cage;
     res[18+gap]+=ratio<.75;
     if(gap==3){dirs[i]=axis*.5;mask[i]=1.;}
    }
    res[22]+=ratio<.75;
    res[23]+=(p==2&&ratio<.75);
    res[24]+=norm(hex);
    res[25]+=norm(q)-6*(1+1./(n-1))+norm(q0)/(n-1);
  }
  for(int i=0;i<n;i++)if(mask[i]){
   res[26]+=norm(dirs[i]);
   for(int j=0;j<i;j++)if(mask[j]){
    double dx=x[2*j]-x[2*i],dy=x[2*j+1]-x[2*i+1];
    dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
    double r2=dx*dx+dy*dy;
    double u=2*real(dirs[i]*conj(dirs[j]));
    res[27]+=u;
    if(r2>=6.6*6.6){res[28]+=u;res[29]+=2;}
   }
  }
  for(int j=0;j<stride;j++)res[j]/=n;
 }
}
