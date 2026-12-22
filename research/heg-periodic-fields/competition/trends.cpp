#include <algorithm>
#include <cmath>
extern "C" void slope(int n,int m,int up,const double*L,const double*p,const double*x0,double*out){
    double det=L[0]*L[3]-L[1]*L[2];
    int stride=n*2+1;
    double R[]={.85,1.2,1.6,2.15,2.65,3.04,4.1,5.5,7.58};
    #pragma omp parallel for
    for(int t=0;t<m;t++){
        auto x=x0+t*2*n;double *v=out+3*t*stride;std::fill_n(v,3*stride,0.);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
            double r1=nearbyint((L[3]*a-L[2]*b)/det),r2=nearbyint((L[0]*b-L[1]*a)/det);
            double dx=a-L[0]*r1-L[2]*r2,dy=b-L[1]*r1-L[3]*r2;
            if(n==64){
                double l=dx*dx+dy*dy;
                for(int k=0;k<4;k++){
                   int z=k%2;double q=k<2?1.:-1.;
                   double c=a-L[0]*(r1+q*z)-L[2]*(r2+q*(1-z)),d=b-L[1]*(r1+q*z)-L[3]*(r2+q*(1-z));
                   if(c*c+d*d<l){dx=c;dy=d;l=c*c+d*d;}
                }
            }
            double r=sqrt(dx*dx+dy*dy);if(r>=R[8])continue;
            double g[3]={},s=(i<up)==(j<up)?1.:-1.;
            if(r<1.3){
                double t=1-r/1.3,d=t*t*t*t*t/(2+s);
                v[0]-=1.3/6*t*d;g[0]=d/r;
            }
            for(int k=8;k>=0&&r<R[k];k--){
                double u=r/R[k],t=1-u,w=t*t*t,z=t*w*(1+4*u),h=-20*w/(R[k]*R[k]);
                v[stride]+=p[k+1]*z;g[1]+=p[k+1]*h;
                v[stride*2]+=s*p[k+10]*z;g[2]+=s*p[k+10]*h;
            }
            for(int k=0;k<3;k++){
                double*o=v+k*stride+1;
                o[2*i]+=dx*g[k];o[2*i+1]+=dy*g[k];o[2*j]-=dx*g[k];o[2*j+1]-=dy*g[k];
            }
        }
    }
}
