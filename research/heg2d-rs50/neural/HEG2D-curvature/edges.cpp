// SPDX-License-Identifier: Apache-2.0
// Sum periodic images before squaring each electron-pair displacement.
#include <cmath>
extern "C" void edges(int count,int n,int up,double scale,const double *p,const double *x,
                      double *f,double *b,double *s,double *H){
    const int m=2*n;
    constexpr double pi=3.14159265358979323846;
    constexpr double beta[]={.65,1.,1.6,2.5,4.,6.5};
    for(int sample=0;sample<count;++sample,x+=m,f+=2,b+=2*m,s+=m,H+=m*m){
        for(int i=2;i<m;i+=2)for(int j=0;j<i;j+=2){
            int sign=((i<2*up)==(j<2*up))?1:-1;
            double z[2],d[2]={},J[2][2]={};
            for(int a=0;a<2;++a){z[a]=x[i+a]-x[j+a];z[a]-=std::nearbyint(z[a]);}
            for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
                double r[]={z[0]+k,z[1]+l},r2=r[0]*r[0]+r[1]*r[1];
                if(r2*4*pi*pi*scale*beta[0]>45)continue;
                double c=0,dc=0;
                for(int q=0;q<6;++q){
                    double a=4*pi*pi*scale*beta[q];
                    if(a*r2>45)break;
                    double w=-pi/156*p[q]*std::exp(-a*r2);
                    c+=w;
                    dc-=2*a*w;
                }
                for(int a=0;a<2;++a){
                    d[a]+=r[a]*c;
                    for(int t=0;t<2;++t)J[a][t]+=c*(a==t)+dc*r[a]*r[t];
                }
            }
            double diag=2*(d[0]*d[0]+d[1]*d[1]);
            f[0]+=diag; f[1]+=sign*diag;
            for(int a=0;a<2;++a){
                double grad=4*(J[a][0]*d[0]+J[a][1]*d[1]);
                b[2*(i+a)]+=grad; b[2*(j+a)]-=grad;
                b[2*(i+a)+1]+=sign*grad; b[2*(j+a)+1]-=sign*grad;
                s[i+a]+=sign*d[a]; s[j+a]-=sign*d[a];
                for(int t=0;t<2;++t){
                    double h=sign*J[a][t];
                    H[(i+a)*m+i+t]+=h; H[(j+a)*m+j+t]+=h;
                    H[(i+a)*m+j+t]-=h; H[(j+a)*m+i+t]-=h;
                }
            }
        }
    }
}
