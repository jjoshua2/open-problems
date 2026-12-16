// SPDX-License-Identifier: Apache-2.0
// Modified from HEG2D-expansion for upper/lower triangular bases with A01=0.
// Pair sum, six gradients, motion and first two matrix derivatives.
#include <cmath>
#include <algorithm>
extern "C" void fields(int n,int N,double scale,const double* A,const double* p,const double* x,const double* v,
                       double* F,double* B,double* g,double* H,double* D){
    constexpr double pi=3.14159265358979323846;
    constexpr double beta[]={.65,1.,1.6,2.5,4.,6.5};
    const int m=2*N;
    for(int t=0;t<n;t++,x+=m,v+=m,F+=6,B+=m*6,g+=m,H+=m*m,D+=m*m){
        for(int i=2;i<m;i+=2) for(int j=0;j<i;j+=2){
            double z[2],w[2];
            for(int a=0;a<2;a++){
                z[a]=x[i+a]-x[j+a];
                w[a]=v[i+a]-v[j+a];
            }
            z[0]-=A[0]*std::nearbyint((z[0]-z[1]*A[2]/A[3])/A[0])+A[2]*std::nearbyint(z[1]/A[3]);
            z[1]-=A[3]*std::nearbyint(z[1]/A[3]);
            for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
                double r[]={z[0]+k*A[0]+l*A[2],z[1]+l*A[3]};
                double s=r[0]*r[0]+r[1]*r[1];
                if(s*4*pi*pi*beta[0]*scale>45)continue;
                double c=0,d=0,e=0;
                for(int b=0;b<6;b++){
                    double a=4*pi*pi*beta[b]*scale;
                    if(s*a>45)break;
                    double h=std::exp(-a*s),f=4*pi/26*h,u=-pi/156*h*p[b];
                    F[b]+=f;
                    for(int q=0;q<2;q++){
                        double val=-2*a*f*r[q];
                        B[6*(i+q)+b]+=val; B[6*(j+q)+b]-=val;
                    }
                    c+=u;d-=2*a*u;e+=4*a*a*u;
                }
                double rw=r[0]*w[0]+r[1]*w[1];
                for(int a=0;a<2;a++){
                    g[i+a]+=c*r[a];g[j+a]-=c*r[a];
                    for(int b=0;b<2;b++){
                        auto add=[&](double* A,double u){
                            A[(i+a)*m+i+b]+=u; A[(j+a)*m+j+b]+=u;
                            A[(i+a)*m+j+b]-=u; A[(j+a)*m+i+b]-=u;
                        };
                        add(H,c*(a==b)+d*r[a]*r[b]);
                        add(D,rw*(d*(a==b)+e*r[a]*r[b])+d*(w[a]*r[b]+r[a]*w[b]));
                    }
                }
            }
        }
    }
}
