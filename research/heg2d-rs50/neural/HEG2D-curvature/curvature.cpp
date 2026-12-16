// SPDX-License-Identifier: Apache-2.0
// Exact partition of D^T (grad D) D by the number of distinct particle labels.
#include <cmath>
#include <vector>
struct Edge {
    double d[2], J[2][2], T[2][2][2];
};
extern "C" void partition(int count,int n,double scale,const double* p,const double *x,double *f,double *b){
    constexpr double pi=3.14159265358979323846;
    constexpr double beta[]={.65,1.,1.6,2.5,4.,6.5};
    for(int sample=0;sample<count;++sample,x+=2*n,f+=2,b+=4*n){
        std::vector<Edge> edges(n*n);
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            Edge &e=edges[i*n+j], &r=edges[j*n+i];
            double z[2];
            for(int a=0;a<2;++a){z[a]=x[2*i+a]-x[2*j+a];z[a]-=std::nearbyint(z[a]);}
            for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
                double h[]={z[0]+k,z[1]+l},s=h[0]*h[0]+h[1]*h[1];
                if(s*4*pi*pi*scale*beta[0]>45)continue;
                double c=0,dc=0,ddc=0;
                for(int q=0;q<6;++q){
                    double a=4*pi*pi*scale*beta[q];
                    if(a*s>45)break;
                    double u=-pi/156*p[q]*std::exp(-a*s);
                    c+=u;dc-=2*a*u;ddc+=4*a*a*u;
                }
                for(int a=0;a<2;a++){
                    e.d[a]+=c*h[a];
                    for(int t=0;t<2;t++){
                        e.J[a][t]+=c*(a==t)+dc*h[a]*h[t];
                        for(int m=0;m<2;m++)
                            e.T[a][t][m]+=dc*((a==t)*h[m]+(a==m)*h[t]+(t==m)*h[a])+ddc*h[a]*h[t]*h[m];
                    }
                }
            }
            for(int a=0;a<2;a++){
                r.d[a]=-e.d[a];
                for(int t=0;t<2;t++)r.J[a][t]=e.J[a][t];
            }
        }
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            auto &e=edges[i*n+j];
            double u[]={2*e.d[0],2*e.d[1]};
            for(int a=0;a<2;a++)for(int t=0;t<2;t++){
                f[0]+=u[a]*e.J[a][t]*u[t];
                for(int m=0;m<2;m++){
                    double grad=u[a]*e.T[a][t][m]*u[t]+4*e.J[a][m]*e.J[a][t]*u[t];
                    b[4*i+2*m]+=grad;
                    b[4*j+2*m]-=grad;
                }
            }
            for(int k=0;k<n;k++)if(k!=i && k!=j){
                auto &s=edges[i*n+k], &r=edges[j*n+k];
                double w[]={s.d[0]-r.d[0],s.d[1]-r.d[1]};
                for(int a=0;a<2;a++)for(int t=0;t<2;t++){
                    f[1]+=(2*u[a]+w[a])*e.J[a][t]*w[t];
                    for(int m=0;m<2;m++){
                        double g=(2*u[a]+w[a])*e.T[a][t][m]*w[t]+4*e.J[a][m]*e.J[a][t]*w[t];
                        double h=2*e.J[a][t]*(w[t]+u[t]);
                        b[4*i+2*m+1]+=g+h*s.J[a][m];
                        b[4*j+2*m+1]-=g+h*r.J[a][m];
                        b[4*k+2*m+1]+=h*(r.J[a][m]-s.J[a][m]);
                    }
                }
            }
        }
    }
}
