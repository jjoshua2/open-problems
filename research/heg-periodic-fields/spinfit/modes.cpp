// Both channels share phases. One member of each +/- pair, coordinates in rs.
#include <cmath>
#include <algorithm>
template<int D> void both(int n,int count,int bands,double k,const int*freq,const double*x,double*y){
    double cr[D][41][128],si[D][41][128];int stride=n*D+1;
    for(int j=0;j<D;j++)for(int i=0;i<n;i++){
        double t=k*x[D*i+j],c=cos(t),s=sin(t),a=1,b=0;
        for(int l=0;l<=20;l++){
            cr[j][20-l][i]=cr[j][20+l][i]=a;
            si[j][20-l][i]=-b;si[j][20+l][i]=b;
            double q=c*a-s*b;b=s*a+c*b;a=q;
        }
    }
    std::fill_n(y,2*stride*bands,0.);
    for(int t=0;t<count;t++){
        auto f=freq+4*t;int h=f[0]+20,l=f[1]+20;
        double *v=y+stride*f[3],*w=v+stride*bands;
        double a[2]={},b[2]={},C[128],S[128];
        for(int j=0;j<2;j++){
            double A=0,B=0;
            #pragma omp simd reduction(+:A,B)
            for(int i=j*n/2;i<(j+1)*n/2;i++){
                double c=cr[0][h][i],s=si[0][h][i],d=cr[1][l][i],e=si[1][l][i];
                double u=c*d-s*e,r=c*e+s*d;
                if constexpr(D==3){double p=cr[2][20+f[2]][i],q=si[2][20+f[2]][i];double z=u*p-r*q;r=u*q+r*p;u=z;}
                A+=(C[i]=u);B+=(S[i]=r);
            }
            a[j]=A;b[j]=B;
        }
        double u=a[0]+a[1],r=b[0]+b[1],g=a[0]-a[1],s=b[0]-b[1];
        *v+=(u*u+r*r)/n-1;*w+=(g*g+s*s)/n-1;
        for(int i=0;i<n;i++){
            double q=2*k*(C[i]*r-S[i]*u)/n,p=2*k*(C[i]*s-S[i]*g)/n*(i<n/2?1:-1);
            for(int j=0;j<D;j++){v[1+D*i+j]+=q*f[j];w[1+D*i+j]+=p*f[j];}
        }
    }
}
extern "C" void channels(int d,int n,int rows,int count,int bands,double k,const int*freq,const double*x,double*y){
    #pragma omp parallel for
    for(int r=0;r<rows;r++)(d==2?both<2>:both<3>)(n,count,bands,k,freq,x+n*d*r,y+r*2*bands*(1+n*d));
}
