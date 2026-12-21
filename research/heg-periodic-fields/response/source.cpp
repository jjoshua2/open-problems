// Differentiate the parent's pair log amplitude U including reciprocal channels.
#include "../lattice/periodic.h"
template<int D>void sources(int n,double r,int tri,const double*p,const double*x,int m,const double *wave,double*y){
 const double L=tri?sqrt(2*n*pi/root3):pow(n*(D==3?4*pi/3:pi),1./D);
 const double radius[]={.85,1.20,1.60,2.15,2.65,3.04,4.1,5.50,7.58};
 const double rc=tri?radius[8]:p[40]/r;double co[2][9]={},grad[128][D]={},v=0.,lap=0.,self=0.;
 if(!tri)for(int s=0;s<2;s++){
    auto a=co[s];for(int j=0;j<8;j++){int l=j+(j>0);a[l]=p[s*8+j]*pow(r,l+3);}
    a[1]=(3*rc*rc*a[0]-r/(D-1.+2*(s==0)))/pow(rc,3);
 }
 C phase[128][D][15];
 if(m)for(int i=0;i<n;i++)for(int a=0;a<D;a++){
    auto z=phase[i][a]+7;z[0]=1;z[1]=polar(1.,2*pi/L*x[D*i+a]);z[-1]=conj(z[1]);
    for(int j=2;j<=5;j++){z[j]=z[j-1]*z[1];z[-j]=conj(z[j]);}
 }
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double d[D],g[D]={},t=0.,q=0.,curv=0.;int s=(i<n/2)!=(j<n/2);
    for(int a=0;a<D;a++)d[a]=x[i*D+a]-x[j*D+a];
    if(tri)Box<2>::frac(d[0],d[1]);
    for(double& u:d)u-=L*nearbyint(u/L);
    if(tri){
      if(fabs(2*d[0]+d[1])>L && fabs(d[0])>=fabs(d[1]))d[0]-=copysign(L,d[0]);
      else if(fabs(d[0]+2*d[1])>L)d[1]-=copysign(L,d[1]);
      Box<2>::cart(d[0],d[1]);
    }
    for(double u:d)t+=u*u;
    t=sqrt(t);
    if(tri){
       if(t<1.3){
          double c=r/(D+(s?-1.:1.)),b=1-t/1.3,f=sq(b*b);
          v-=c*1.3/6*f*b*b;q+=c*f*b/t;curv-=5*c/1.3*f;
       }
       for(int l=8;l>=0&&t<radius[l];l--){
          double a=t/radius[l],b=1-a,h=b*b*b,u=p[1+l]+(s?-1:1)*p[10+l];
          v+=u*h*b*(1+4*a);q-=20*h*u/sq(radius[l]);curv-=20*b*b*(1-4*a)*u/sq(radius[l]);
       }
    }else if(t<rc){
       double P=0,Q=0,R=0,b=t-rc;
       for(int l=8;l>=0;l--){R=R*t+2*Q;Q=Q*t+P;P=P*t+co[s][l];}
       curv=b*(6*P+b*(6*Q+b*R));q=b*b*(3*P+b*Q)/t;v+=b*b*b*P;
    }
    lap+=2*(curv+(D-1)*q);
    for(int a=0;a<D;a++)g[a]=q*d[a];
    for(int l=0;l<m;l++){
       auto z=wave+l*(D+2);double w=2*(z[D]+(s?-1.:1.)*z[D+1]);C P=1.;double k=2*pi/L;
       for(int a=0;a<D;a++){int h=7+int(z[a]);P*=phase[i][a][h]*conj(phase[j][a][h]);}
       v+=w*real(P);
       for(int a=0;a<D;a++){g[a]-=w*imag(P)*k*z[a];lap-=2*w*real(P)*sq(k*z[a]);}
    }
    for(int a=0;a<D;a++){self+=2*g[a]*g[a];grad[i][a]+=g[a];grad[j][a]-=g[a];}
 }
 y[0]=v;y[1]=lap;y[2]=self;y[3]=0.;
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){double q=grad[i][a];y[3]+=q*q;y[4+i*D+a]=q;}
}
extern "C" void sources(int d,int n,double r,int tri,const double*p,int rows,const double*x,int m,const double*wave,double*y){
 if(n<2||n>128)return;
 #pragma omp parallel for
 for(int j=0;j<rows;j++)(d==3?sources<3>:sources<2>)(n,r,tri,p,x+j*n*d,m,wave,y+j*(4+n*d));
}
