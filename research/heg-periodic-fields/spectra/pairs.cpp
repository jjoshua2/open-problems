// Sum over a half-plane of charge modes, using a power recurrence. Metric coordinates in rs.
#include <cmath>
#include <algorithm>
extern "C" void fourier(int n,int rows,int count,int bands,double k,const int*freq,const double*x,double*y){
 #pragma omp parallel for
 for(int r=0;r<rows;r++){
    double real[2][41][128],imag[2][41][128];
    for(int j=0;j<2;j++)for(int i=0;i<n;i++){
       double t=k*x[2*(n*r+i)+j],c=cos(t),s=sin(t),a=1,b=0;
       for(int k=0;k<=20;k++){
          real[j][20-k][i]=real[j][20+k][i]=a;imag[j][20-k][i]=-b;imag[j][20+k][i]=b;
          double q=a*c-b*s;b=a*s+b*c;a=q;
       }
    }
    double*o=y+(2*n+1)*bands*r;std::fill_n(o,bands*(2*n+1),0.);
    for(int t=0;t<count;t++){
        int h=freq[3*t]+20,l=freq[3*t+1]+20;
        double *v=o+freq[3*t+2]*(2*n+1);double a=0,b=0,u[128],w[128];
        #pragma omp simd reduction(+:a,b)
        for(int i=0;i<n;i++){
            double c=real[0][h][i],s=imag[0][h][i],d=real[1][l][i],e=imag[1][l][i];
            a+=(u[i]=c*d-s*e);b+=(w[i]=c*e+s*d);
        }
        v[0]+=(a*a+b*b)/n-1;
        for(int i=0;i<n;i++){double q=2*k*(u[i]*b-w[i]*a)/n;v[2*i+1]+=q*(h-20);v[2*i+2]+=q*(l-20);}
    }
 }
}
