// SPDX-License-Identifier: Apache-2.0
// Sum the six charge kernels in a single traversal. Coordinates are fractional.
#include <cmath>
extern "C" void trail(int count, const double* x, const double* v, const double* par,
                      double* P, double* B, double* g, double* H, double* D) {
    constexpr int m=52;
    constexpr double pi=3.14159265358979323846;
    const double widths[]={.65,1.,1.6,2.5,4.,6.5};
    for (int n=0;n<count;n++,x+=m,v+=m,P++,B+=m,g+=m,H+=m*m,D+=m*m) {
        for (int i=2;i<m;i+=2) for (int j=0;j<i;j+=2) {
            double z[2], w[2];
            for (int a=0;a<2;a++) {
                double d=x[i+a]-x[j+a];
                z[a]=d-std::nearbyint(d);
                w[a]=v[i+a]-v[j+a];
            }
            for (int k=-1;k<=1;k++) for (int l=-1;l<=1;l++) {
                double r[]={z[0]+k,z[1]+l};
                double s=r[0]*r[0]+r[1]*r[1];
                double val=0, grad=0, c=0, dc=0, ddc=0;
                if (s*4*pi*pi*.65>45) continue;
                for (int a=0;a<6;a++) {
                    double b=4*pi*pi*widths[a];
                    if (s*b>45) break;
                    double f=std::exp(-b*s);
                    double u=par[6+a]*(4*pi/26)*f, t=par[a]*(-pi/156)*f;
                    val+=u; grad-=2*b*u;
                    c+=t; dc-=2*b*t; ddc+=4*b*b*t;
                }
                *P+=val;
                double rw=r[0]*w[0]+r[1]*w[1];
                for (int a=0;a<2;a++) {
                    B[i+a]+=grad*r[a]; B[j+a]-=grad*r[a];
                    g[i+a]+=c*r[a]; g[j+a]-=c*r[a];
                    for (int b=0;b<2;b++) {
                        auto add=[&](double* A, double u) {
                            A[(i+a)*m+i+b]+=u; A[(j+a)*m+j+b]+=u;
                            A[(i+a)*m+j+b]-=u; A[(j+a)*m+i+b]-=u;
                        };
                        add(H,c*(a==b)+dc*r[a]*r[b]);
                        add(D,rw*(dc*(a==b)+ddc*r[a]*r[b])+dc*(w[a]*r[b]+r[a]*w[b]));
                    }
                }
            }
        }
    }
}
