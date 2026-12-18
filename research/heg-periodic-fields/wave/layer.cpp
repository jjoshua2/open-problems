// Analytic log correction with first derivatives and trace of Hessian.
// Coefficients are 4 blocks of 8, then 8 shell coefficients and an offset.
#include <cmath>
#include <algorithm>
#include <complex>
using namespace std;
namespace {
inline double sq(double v){return v*v;}
template<int D> void field(int n,int u,double k,int order,const double*x,const double*c,double*out){
  double a=c[40],lap=0,*grad=out+2;
  const double widths[4]={.48,.68,.95,1.35};
  if constexpr(D==2){
    int ms[]={1,2,4,5,8,9,10,13};
    for(int p=0;p<=3;p++)for(int q=-3;q<=3;q++){
      int m=p*p+q*q;if((p==0&&q<=0)||m>13)continue;
      int l=find(ms,ms+8,m)-ms;
      if(l==8||!c[32+l])continue;
      complex<double>z[116],h=0;
      for(int j=0;j<n;j++)h+=(z[j]=polar(1.,k*(p*x[2*j]+q*x[2*j+1])));
      double v=c[32+l]*(norm(h)-n);
      a+=v;lap-=2*k*k*m*v;
      for(int j=0;j<n;j++){
        double y=-2*k*c[32+l]*imag(z[j]*conj(h));
        grad[2*j]+=p*y;grad[2*j+1]+=q*y;
      }
    }
  }
  constexpr int F=D==2?4:3;
  for(int i=0;i<n;i++){
    double t[116]={},s[116][D],tr[116]={},ss[116]={};
    double h[116][F],dh[116][F][D]={},lh[116][F];
    int spin[116];
    for(int j=0;j<n;j++)if(i!=j){
      spin[j]=(i<u)!=(j<u);
      for(int d=0;d<D;d++){
        double z=k*(x[D*i+d]-x[D*j+d]),cs=cos(z),sn=sin(z),v=1-cs;
        double A=order==6?1./6:0,B=order==6?2./45:0;
        double b=1+2*A*v+3*B*v*v,e=2*A+6*B*v;
        t[j]+=v*(1+v*(A+B*v))/(k*k);
        h[j][d]=s[j][d]=sn*b/k;
        tr[j]+=(dh[j][d][d]=cs*b+sn*sn*e);
        lh[j][d]=k*sn*(-b+3*cs*e+6*B*sn*sn);
        ss[j]+=sq(s[j][d]);
      }
      if constexpr(D==2){
        double l=s[j][0],r=s[j][1],p=dh[j][0][0],q=dh[j][1][1],f=lh[j][0],g=lh[j][1];
        h[j][2]=.5*(l*l-r*r);h[j][3]=l*r;
        dh[j][2][0]=l*p;dh[j][2][1]=-r*q;lh[j][2]=p*p+l*f-q*q-r*g;
        dh[j][3][0]=p*r;dh[j][3][1]=l*q;lh[j][3]=f*r+l*g;
      }
    }
    for(int l=0;l<4;l++){
      const double *w=c+8*l;
      double b=1/sq(widths[l]),f[116],Z[2][F]={},J[2][F][D]={};
      for(int j=0;j<n;j++)if(i!=j){
        f[j]=exp(-b*t[j]);
        for(int e=0;e<F;e++)Z[spin[j]][e]+=f[j]*h[j][e];
      }
      for(int j=0;j<n;j++)if(i!=j){
        int r=spin[j];double g=f[j],lg=b*(b*ss[j]-tr[j]),dv[D]={};
        a+=.5*w[r]*g;lap+=w[r]*g*lg;
        for(int d=0;d<D;d++)dv[d]=-.5*w[r]*g*b*s[j][d];
        for(int e=0;e<F;e++){
          auto p=w+(e>=D?5:2);double factor=e>=D?2:1;
          double q=factor*(p[r]*(Z[r][e]-g*h[j][e])+p[2]*Z[1-r][e]);
          a+=g*h[j][e]*q;
          double ll=lh[j][e]+lg*h[j][e];
          for(int d=0;d<D;d++){
            ll-=2*b*s[j][d]*dh[j][e][d];
            double y=g*(dh[j][e][d]-b*s[j][d]*h[j][e]);
            J[r][e][d]+=y;lap-=2*factor*p[r]*sq(y);dv[d]+=2*q*y;
          }
          lap+=4*q*g*ll;
        }
        for(int d=0;d<D;d++){grad[i*D+d]+=dv[d];grad[j*D+d]-=dv[d];}
      }
      for(int e=0;e<F;e++)for(int d=0;d<D;d++){
        auto p=w+(e>=D?5:2);double A=J[0][e][d],B=J[1][e][d];
        lap+=(e>=D?4:2)*(p[0]*A*A+p[1]*B*B+2*p[2]*A*B);
      }
    }
  }
  double z=1+pow(a/1.5,6),v=order?a*pow(z,-1./6):tanh(a);
  double b=order?pow(z,-7./6):1-v*v,h=order?-7*pow(a/1.5,5)/(1.5*z):-2*v;
  for(int j=0;j<n*D;j++){lap+=h*sq(grad[j]);grad[j]*=b;}
  out[0]=v;out[1]=lap*b;
}
}
extern "C" void layer2(int d,int n,int u,double k,int order,double*c,int count,double*x,double*y){
 #pragma omp parallel for
 for(int j=0;j<count;j++)(d==2?field<2>:field<3>)(n,u,k,order,x+j*d*n,c,y+j*(d*n+2));
}
