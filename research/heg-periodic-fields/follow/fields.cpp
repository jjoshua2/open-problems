// Density products with zero total wave vector. Each line (feature,a,b,c) is
// rho_a rho_b [rho_c]; a negative c denotes a pair.
#include <complex>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace std;
using Z=complex<double>;
constexpr int N=54,H=162;
extern "C" void features(int rows,int nq,const double *q,int nt,const int *terms,int nf,
                         const double *x,const double *weights,double *out){
 #pragma omp parallel
 {
    double unit=0;
    for(int j=0;j<3*nq;j++)if(q[j]!=0&&(unit==0||abs(q[j])<unit))unit=abs(q[j]);
    vector<int> index(3*nq);
    for(int j=0;j<3*nq;j++)index[j]=5+lround(q[j]/unit);
    Z table[3][11][N];
    vector<Z> phase(nq*N),rho(nq),sens(nq);
    #pragma omp for schedule(static)
    for(int row=0;row<rows;row++){
        const double *y=x+row*H;
        for(int d=0;d<3;d++)for(int j=0;j<N;j++){
            Z z=polar(1.,unit*y[3*j+d]),v=1.;
            table[d][5][j]=v;
            for(int l=1;l<=5;l++){
                v*=z;table[d][5+l][j]=v;table[d][5-l][j]=conj(v);
            }
        }
        for(int a=0;a<nq;a++){
            Z s=0;
            for(int j=0;j<N;j++){
                Z z=table[0][index[3*a]][j]*table[1][index[3*a+1]][j]*table[2][index[3*a+2]][j];
                phase[a*N+j]=z;s+=z;
            }
            rho[a]=s;
        }
        auto dot=[&](int a,int b){
            double s=0;for(int d=0;d<3;d++)s+=q[3*a+d]*q[3*b+d];
            return s;
        };
        int start=0;
        for(int f=0;f<(weights?1:nf);f++){
            double *r=out+(row*(weights?1:nf)+f)*(H+2);
            fill_n(r,H+2,0.);
            fill(sens.begin(),sens.end(),Z(0.));
            for(;start<nt;start++){
                auto p=terms+4*start;
                if(!weights&&p[0]!=f)break;
                double u=weights?weights[p[0]]:1.;
                int a=p[1],b=p[2],c=p[3];
                Z v=u*(c<0?Z(1.):rho[c]);
                double z=real(rho[a]*rho[b]*v);
                r[0]+=z;
                sens[a]+=rho[b]*v;sens[b]+=rho[a]*v;
                r[1]-=(dot(a,a)+dot(b,b))*z;
                if(c>=0){
                    sens[c]+=u*rho[a]*rho[b];
                    r[1]-=dot(c,c)*z+2*u*(dot(a,b)*norm(rho[c])+dot(a,c)*norm(rho[b])+dot(b,c)*norm(rho[a]));
                }else r[1]-=2*u*dot(a,b)*N;
            }
            for(int a=0;a<nq;a++){
                if(sens[a]==Z(0.))continue;
                for(int j=0;j<N;j++){
                    double g=-imag(phase[a*N+j]*sens[a]);
                    for(int d=0;d<3;d++)r[2+j*3+d]+=g*q[3*a+d];
                }
            }
        }
    }
 }
}
