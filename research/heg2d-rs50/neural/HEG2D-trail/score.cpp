// SPDX-License-Identifier: Apache-2.0
// Gradient of divergence of the velocity, plus charge and spin radial fields.
#include <cmath>
extern "C" void scores(int count, const double* x, const double* par, double* dl,
                       double* vec, double* div) {
    constexpr double pi=3.14159265358979323846;
    const double widths[]={.65,1.,1.6,2.5,4.,6.5};
    for (int n=0;n<count;n++,x+=52,dl+=52,vec+=12*52,div+=12) {
        for (int i=2;i<52;i+=2) for (int j=0;j<i;j+=2) {
            double z[2];
            for (int a=0;a<2;a++) {
                double d=x[i+a]-x[j+a];
                z[a]=d-std::nearbyint(d);
            }
            for (int k=-1;k<=1;k++) for (int l=-1;l<=1;l++) {
                double r[]={z[0]+k,z[1]+l};
                double s=r[0]*r[0]+r[1]*r[1];
                for (int a=0;a<6;a++) {
                    double b=4*pi*pi*widths[a];
                    if (b*s>45) break;
                    double c=-pi/156*std::exp(-b*s);
                    double t=-4*b*c*(4-2*b*s)*par[a];
                    for (int d=0;d<2;d++) {
                        dl[i+d]+=t*r[d]; dl[j+d]-=t*r[d];
                    }
                    for (int m=a;m<12;m+=6) {
                        double u=(m>=6 && i>=26 && j<26)?-c:c;
                        div[m]+=2*u*(2-2*b*s);
                        for (int d=0;d<2;d++) {
                            vec[52*m+i+d]+=u*r[d]; vec[52*m+j+d]-=u*r[d];
                        }
                    }
                }
            }
        }
    }
}
