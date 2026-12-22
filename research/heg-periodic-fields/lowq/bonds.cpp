#include <cmath>
#include <algorithm>
// One mode of each +/- pair. Spectral weights already include the phase and normalization.
extern "C" void moments(int m,int n,int k,int lim,const int*G,const double*x,const double*w,double*y,double*Z){
 #pragma omp parallel for
 for(int r=0;r<m;r++){
    double R[2][81][128],I[2][81][128],U[128]={},V[128]={};
    for(int j=0;j<2;j++)for(int i=0;i<n;i++){
       double t=x[2*(n*r+i)+j],c=cos(t),s=sin(t),a=1,b=0;
       for(int l=0;l<=lim;l++){
          R[j][lim-l][i]=R[j][lim+l][i]=a;
          I[j][lim-l][i]=-b;I[j][lim+l][i]=b;
          double q=a*c-b*s;b=a*s+b*c;a=q;
       }
    }
    double pair=0.;
    for(int t=0;t<k;t++){
        int h=G[2*t]+lim,l=G[2*t+1]+lim;
        double a=0,b=0,A=0,B=0,u[128],v[128];
        #pragma omp simd reduction(+:a,b,A,B)
        for(int i=0;i<n;i++){
            double c=R[0][h][i],s=I[0][h][i],d=R[1][l][i],e=I[1][l][i],z=i<n/2?1.:-1.;
            double p=u[i]=c*d-s*e,q=v[i]=c*e+s*d;
            a+=z*p;b+=z*q;A+=p;B+=q;
        }
        y[2*(r*k+t)]=(a*a+b*b)/n;
        double C=y[2*(r*k+t)+1]=(A*A+B*B)/n;
        pair+=w[3*t+2]*(C-1)*n;
        if(w[3*t]!=0.||w[3*t+1]!=0.){
            for(int i=0;i<n;i++){
                double t0=2.*((i<n/2?1.:-1.)*(u[i]*a+v[i]*b)-1)/n;
                U[i]+=t0*w[3*t];V[i]+=t0*w[3*t+1];
            }
        }
    }
    double self=0;for(int i=0;i<n;i++)self+=U[i]*U[i]+V[i]*V[i];
    Z[2*r]=self;Z[2*r+1]=pair;
 }
}
