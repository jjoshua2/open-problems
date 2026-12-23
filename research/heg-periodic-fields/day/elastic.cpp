// Quadratic forms of long-wavelength charge and Bragg-sideband fields.
// For each q, waves are q, followed by six pairs (q+G, -G).
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
using namespace std;
using Z=complex<double>;
extern "C" void elastic(int count,int n,int nk,int nf,const int* ids,const double*q,
        const double*scale,const int*offset,const int*index,const double*weight,
        const double*x,const double*w,double*out){
    int h=2*n;
    #pragma omp parallel
    {
        vector<Z> plane(2*65*n),v(4*(h+2)),wave(13*n);
        auto z=[&](int a,int b){return plane.data()+(65*a+32+b)*n;};
        auto field=[&](int a){return v.data()+(h+2)*a;};
        #pragma omp for schedule(static)
        for(int row=0;row<count;row++){
            int f=w?1:nf;
            auto o=out+(size_t)row*f*(h+2);
            fill_n(o,f*(h+2),0.);
            const auto X=x+row*h;
            for(int i=0;i<n;i++)for(int a=0;a<2;a++){
                // X are fractional coordinates
                Z r=polar(1.,2*M_PI*X[2*i+a]),t=1.;
                z(a,0)[i]=1.;
                for(int b=1;b<=32;b++){
                    t*=r;
                    z(a,b)[i]=t;z(a,-b)[i]=conj(t);
                }
            }
            for(int k=0;k<nk;k++){
                auto Q=q+2*13*k;
                auto dot=[&](int a,int b){return Q[2*a]*Q[2*b]+Q[2*a+1]*Q[2*b+1];};
                Z rho[13]={};
                for(int j=0;j<13;j++){
                    auto u=ids+2*(k*13+j);
                    auto a=z(0,u[0]),b=z(1,u[1]);
                    for(int i=0;i<n;i++){
                        Z r=a[i]*b[i];wave[j*n+i]=r;rho[j]+=r;
                    }
                }
                fill(v.begin(),v.end(),Z{});
                field(0)[0]=rho[0];
                field(0)[1]=-dot(0,0)*rho[0];
                for(int i=0;i<h;i++)field(0)[i+2]=Z(0,Q[i%2])*wave[i/2];
                for(int j=0;j<6;j++){
                    int a=1+2*j,b=a+1;
                    auto d=scale+(6*k+j)*3;
                    Z val=rho[a]*rho[b],lap=-(dot(a,a)+dot(b,b))*val-2*dot(a,b)*rho[0];
                    for(int t=0;t<3;t++){
                        field(t+1)[0]+=val*d[t];field(t+1)[1]+=lap*d[t];
                    }
                    Z A[2],B[2];
                    for(int l=0;l<2;l++){
                        A[l]=Z(0,Q[2*a+l])*rho[b];
                        B[l]=Z(0,Q[2*b+l])*rho[a];
                    }
                    for(int i=0;i<h;i++){
                        Z r=A[i%2]*wave[a*n+i/2]+B[i%2]*wave[b*n+i/2];
                        for(int t=0;t<3;t++)field(t+1)[i+2]+=r*d[t];
                    }
                }
                double matrix[4][4]={};
                auto add=[&](int a,int b,double c,double *y){
                    if(!c)return;
                    auto p=field(a),r=field(b);
                    double t=0;
                    for(int i=2;i<h+2;i++){
                        y[i]+=c*real(p[i]*conj(r[0])+p[0]*conj(r[i]));
                        t+=real(p[i]*conj(r[i]));
                    }
                    y[0]+=c*real(p[0]*conj(r[0]));
                    y[1]+=c*(real(p[1]*conj(r[0])+p[0]*conj(r[1]))+2*t);
                };
                for(int j=offset[k];j<offset[k+1];j++){
                    int a=index[3*j],b=index[3*j+1],l=index[3*j+2];
                    double c=weight[j];
                    if(w)matrix[a][b]+=w[l]*c;
                    else add(a,b,c,o+l*(h+2));
                }
                if(w)for(int a=0;a<4;a++)for(int b=a;b<4;b++)add(a,b,matrix[a][b],o);
            }
        }
    }
}
