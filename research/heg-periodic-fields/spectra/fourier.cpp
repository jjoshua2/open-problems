#include <cmath>
// Input fractional phases in radians. Return positive-half structure factors.
extern "C" void spinwaves(int m,int n,int count,int limit,const int*g,const double*x,double*y){
 #pragma omp parallel for
 for(int r=0;r<m;r++){
    double real[2][81][128],imag[2][81][128];
    for(int j=0;j<2;j++)for(int i=0;i<n;i++){
       double t=x[2*(n*r+i)+j],c=cos(t),s=sin(t),a=1,b=0;
       for(int k=0;k<=limit;k++){
          real[j][limit-k][i]=real[j][limit+k][i]=a;
          imag[j][limit-k][i]=-b;imag[j][limit+k][i]=b;
          double q=a*c-b*s;b=a*s+b*c;a=q;
       }
    }
    for(int t=0;t<count;t++){
        int h=g[2*t]+limit,l=g[2*t+1]+limit;
        double a=0,b=0;
        #pragma omp simd reduction(+:a,b)
        for(int i=0;i<n;i++){
            double c=real[0][h][i],s=imag[0][h][i],d=real[1][l][i],e=imag[1][l][i],z=i<n/2?1.:-1.;
            a+=z*(c*d-s*e);b+=z*(c*e+s*d);
        }
        y[r*count+t]=(a*a+b*b)/n;
    }
 }
}
