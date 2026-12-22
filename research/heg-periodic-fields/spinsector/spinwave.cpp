// Apply P = I-11'/N to each plane wave tangent and its gradients. No rank-4 arrays.
#include <cmath>
#include <algorithm>
#include <complex>
using C=std::complex<double>;
constexpr int M=5;
void sum(int n,const double*L,const double*q,const double*x,double*out){
    double det=L[0]*L[3]-L[1]*L[2];
    double u[128][M]={},J[128][2][M]={},Q[2*M*M]={};
    C z[128],total[M]={},grad[128][2][M]={};
    double r0[M]={0,2.15,3.04,4.1,5.5};
    for(int i=0;i<n;i++)z[i]=std::polar(1.,q[0]*x[2*i]+q[1]*x[2*i+1]);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double a=x[2*i]-x[2*j],b=x[2*i+1]-x[2*j+1];
        double t=nearbyint((L[3]*a-L[2]*b)/det),v=nearbyint((L[0]*b-L[1]*a)/det);
        double d[]={a-L[0]*t-L[2]*v,b-L[1]*t-L[3]*v};
        double r2=d[0]*d[0]+d[1]*d[1];
        if(r2>=5.5*5.5)continue;
        double h=d[0]*q[0]+d[1]*q[1],df[2][M]={};
        for(int m=M-1;m>0;m--){
            double g=1./(r0[m]*r0[m]),f=1.-r2*g;if(f<=0)break;
            double w=f*f*f;
            u[i][m]+=h*w;u[j][m]-=h*w;
            for(int k=0;k<2;k++){
                double y=df[k][m]=q[k]*w-6*h*g*f*f*d[k];
                J[i][k][m]+=y;J[j][k][m]+=y;
                grad[i][k][m]-=C(0,y)*z[j];grad[j][k][m]-=C(0,y)*z[i];
            }
        }
        for(int m=1;m<M;m++)for(int l=1;l<M;l++)
            Q[M*M+m*M+l]+=2*(df[0][m]*df[0][l]+df[1][m]*df[1][l]);
    }
    for(int i=0;i<n;i++){
        for(int m=0;m<M;m++)total[m]+=z[i]*C(m==0,u[i][m]);
        for(int m=0;m<M;m++)for(int l=0;l<M;l++)Q[m*M+l]+=(m==0&&l==0)+u[i][m]*u[i][l];
        for(int k=0;k<2;k++){
            C a[M];
            for(int m=0;m<M;m++){
                a[m]=C(-q[k]*u[i][m],m==0?q[k]:J[i][k][m]);
                grad[i][k][m]+=z[i]*a[m];
            }
            for(int m=0;m<M;m++)for(int l=0;l<M;l++)
                Q[M*M+m*M+l]+=real(conj(a[m])*a[l])-real(conj(grad[i][k][m])*grad[i][k][l])/n;
        }
    }
    for(int m=0;m<M;m++)for(int l=0;l<M;l++)Q[m*M+l]-=real(conj(total[m])*total[l])/n;
    std::copy_n(Q,2*M*M,out);
}
extern "C" void mat(int n,int ns,const double*L,const double*q,const double*x,double*out){
    #pragma omp parallel for
    for(int i=0;i<ns;i++)sum(n,L,q,x+i*2*n,out+i*2*M*M);
}
