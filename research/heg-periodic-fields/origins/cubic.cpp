// Periodic potential on the unwrapped lattice chart, and the cubic Taylor term on a filtered displacement.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
using namespace std;
using C=complex<double>;
struct Wave {int a,b,c;double w;};
extern "C" void chart(int n,int m,double L,double*X,double*Z,double*T,double*Y){
 const double alpha=4.4/L,k=2*M_PI/L;
 vector<Wave> waves;
 for(int a=0;a<=8;a++)for(int b=-8;b<=8;b++)for(int c=-8;c<=8;c++){
    if(!a&&(b<0||(!b&&c<=0)))continue;
    int q=a*a+b*b+c*c;if(q>64)continue;
    waves.push_back({a+8,b+8,c+8,4*M_PI*exp(-k*k*q/(4*alpha*alpha))/(L*L*L*k*k*q)});
 }
 #pragma omp parallel for
 for(int row=0;row<m;row++){
   auto x=X+row*3*n,z=Z+row*3*n,y=Y+row*(2+n*3);
   fill_n(y,3*n+2,0.);double E=-n*alpha/sqrt(M_PI)-n*n*M_PI/(2*alpha*alpha*L*L*L);
   C H[54][3][17];
   for(int i=0;i<n;i++){
     for(int a=0;a<3;a++){
       C*v=H[i][a]+8;v[0]=1.;v[1]=polar(1.,k*x[3*i+a]);v[-1]=conj(v[1]);
       for(int h=2;h<=8;h++){v[h]=v[h-1]*v[1];v[-h]=conj(v[h]);}
     }
     for(int j=0;j<=i;j++){
        double d[3],u[3];
        for(int a=0;a<3;a++){
            double t=x[i*3+a]-x[j*3+a];d[a]=t-L*nearbyint(t/L);u[a]=z[i*3+a]-z[j*3+a];
        }
        if(i!=j){
            auto w=T+(i*n+j)*27;
            for(int a=0;a<3;a++){
              double v=0.;
              for(int b=0;b<3;b++)for(int c=0;c<3;c++)v+=w[9*a+3*b+c]*u[b]*u[c];
              y[1]+=v*u[a]/6;y[2+i*3+a]+=v/2;y[2+j*3+a]-=v/2;
            }
        }
        for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
           double r0=d[0]+L*a,r1=d[1]+L*b,r2=d[2]+L*c;
           double q=r0*r0+r1*r1+r2*r2;
           if(q>0 && q<2.25*L*L){double r=sqrt(q);E+=(i==j?.5:1.)*erfc(alpha*r)/r;}
        }
     }
   }
   for(auto p:waves){
     C rho=0.;for(int i=0;i<n;i++)rho+=H[i][0][p.a]*H[i][1][p.b]*H[i][2][p.c];
     E+=p.w*norm(rho);
   }
   y[0]=E;
 }
}
