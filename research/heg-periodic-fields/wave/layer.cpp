// Analytic log correction with first derivatives and trace of Hessian.
// Coefficients are 4 blocks of 8, then 8 shell coefficients and an offset.
#include <cmath>
#include <algorithm>
#include <complex>
using namespace std;
namespace {
inline double sq(double v){return v*v;}
template<int D,bool tensor=false> void field(int n,int u,double k,int order,const double*x,const double*c,double*out){
  double a=tensor?0:c[40],lap=0,*grad=out+2;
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
  constexpr int F=D==2?4:(tensor?12:3);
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
      if constexpr(tensor){
        double lapss=0;
        for(int t=0;t<3;t++)lapss+=2*(sq(dh[j][t][t])+s[j][t]*lh[j][t]);
        for(int a=0;a<3;a++)for(int b=0;b<3;b++){
          int r=3+3*a+b;
          h[j][r]=s[j][a]*s[j][b]-(a==b?ss[j]/3:0);
          lh[j][r]=s[j][a]*lh[j][b]+s[j][b]*lh[j][a]+(a==b?2*sq(dh[j][a][a])-lapss/3:0);
          for(int d=0;d<3;d++)dh[j][r][d]=dh[j][d][d]*((d==a?s[j][b]:0)+(d==b?s[j][a]:0)-(a==b?2*s[j][d]/3:0));
        }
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
          auto p=w+(e>=D?5:2);double factor=D==2&&e>=D?2:1;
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
        lap+=(D==2&&e>=D?4:2)*(p[0]*A*A+p[1]*B*B+2*p[2]*A*B);
      }
    }
  }
  if constexpr(tensor){out[0]=a;out[1]=lap;return;}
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
// Extra raw shells, traceless tensors, and the two pre-existing bounded fields.
extern "C" void cubic(double k,double*c,double*s,double*v,int count,double*x,double*y){
 #pragma omp parallel for
 for(int i=0;i<count;i++){
   double *z=x+42*i,*p=y+44*i,old[44]={},spec[44]={};
   field<3>(14,7,k,6,z,c,old);
   field<3,true>(14,7,k,6,z,v,p);
   p[0]+=v[46];spec[0]=-s[1];
   int ns[]={1,2,3,4,5,6,8,9,10,11,12,13};
   for(int a=0;a<=3;a++)for(int b=-3;b<=3;b++)for(int d=-3;d<=3;d++){
     int m=a*a+b*b+d*d;
     if(!(a>0||b>0||(b==0&&d>0))||m>13)continue;
     int l=find(ns,ns+12,m)-ns;if(l==12)continue;
     complex<double> u[14],q=0;
     for(int j=0;j<14;j++)q+=(u[j]=polar(1.,k*(a*z[3*j]+b*z[3*j+1]+d*z[3*j+2])));
     double f=norm(q)-14;
     for(int t=0;t<2;t++){
       double coeff=t?s[m+1]:v[32+l];double*o=t?spec:p;
       o[0]+=coeff*f;o[1]-=2*k*k*m*coeff*f;
       for(int j=0;j<14;j++){
         double h=-2*k*coeff*imag(u[j]*conj(q));
         o[2+3*j]+=h*a;o[3+3*j]+=h*b;o[4+3*j]+=h*d;
       }
     }
   }
   spec[0]=tanh(spec[0]*s[0]);double sl=(1-sq(spec[0]))*s[0];
   for(int j=2;j<44;j++){spec[1]-=2*spec[0]*s[0]*sq(spec[j]);spec[j]*=sl;}
   spec[1]*=sl;
   for(int j=0;j<44;j++)p[j]+=v[44]*old[j]+v[45]*spec[j];
   double a=p[0]/1.5,h=1+pow(a,6),b=pow(h,-7./6);
   for(int j=2;j<44;j++){p[1]-=7*pow(a,5)*sq(p[j])/(1.5*h);p[j]*=b;}
   p[0]*=pow(h,-1./6);p[1]*=b;
   for(int j=0;j<44;j++)p[j]+=old[j];
 }
}
