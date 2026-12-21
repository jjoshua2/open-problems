// Compact, distinct triples in 2D/3D. Values and all gradients, O(N^2) at fixed channels.
#include "../lattice/periodic.h"
constexpr int B=4,P=5,F=2*P+4*B*(B+1)/2;
constexpr double R=3;
template<int D>struct Work{
 int n,h;double L;bool tri;
 struct Bond {int j;double r[D],t,s,w[B],q[B];};
 Work(int N,bool T):n(N),h(N*D+1),tri(T){L=tri?sqrt(2*n*pi/sqrt(3.)):pow(n*(D==2?pi:4*pi/3),1./D);}
 void calc(const double*x,double*z) const{
   fill_n(z,h*F,0.);
   for(int i=0;i<n;i++){
     Bond bonds[128];int nb=0;
     double a[B]={},b[B][D]={},c[B][D][D]={},e[B][D][D][D]={};
     for(int j=0;j<n;j++)if(i!=j){
       Bond&v=bonds[nb];v.j=j;
       for(int t=0;t<D;t++)v.r[t]=x[i*D+t]-x[j*D+t];
       if(tri)Box<D>::frac(v.r[0],v.r[1]);
       for(int t=0;t<D;t++)v.r[t]-=L*nearbyint(v.r[t]/L);
       if(tri)Box<D>::cart(v.r[0],v.r[1]); // R is strictly within the inscribed parallelogram.
       double t=0;for(double&u:v.r){u/=R;t+=u*u;}
       if(t>=1)continue;
       nb++;v.t=t;v.s=((i<n/2)==(j<n/2))?1.:-1.;
       double l=1-t,w=l*l*l,q=-3*l*l;
       for(int k=0;k<P;k++){
          if(k<2)for(int m=0;m<=2;m+=2){
             int p=k+m;double g=m?v.s:1;
             a[p]+=(v.w[p]=g*w);v.q[p]=g*q;
             for(int u=0;u<D;u++){
               double f=v.w[p]*v.r[u];b[p][u]+=f;
               for(int y=0;y<D;y++){
                 double f2=f*v.r[y];c[p][u][y]+=f2;
                 for(int t=0;t<D;t++)e[p][u][y][t]+=f2*v.r[t];
               }
             }
          }
          if(j<i)for(int m=0;m<=P;m+=P){
             auto Y=z+h*(m+k);double s=m?v.s:1.;Y[0]+=w*s;
             for(int u=0;u<D;u++){
               double g=2*q*s*v.r[u]/R;
               Y[1+i*D+u]+=g;Y[1+j*D+u]-=g;
             }
          }
          q=q*(t-.42)+w;w*=t-.42;
       }
     }
     for(int j=0;j<nb;j++){
        auto&v=bonds[j];auto r=v.r;
        // For each harmonic, form H_l(r) . sum_{k!=j} w_k H_l(r_k).
        double V[4][B],G[4][B][D];
        for(int k=0;k<B;k++){
           double t=v.t;
           V[0][k]=a[k]-v.w[k];V[1][k]=V[2][k]=V[3][k]=0.;
           double c0=0,b0[D]={};
           for(int m=0;m<D;m++){
              c0+=c[k][m][m];for(int u=0;u<D;u++)b0[u]+=e[k][m][m][u];
           }
           double dot=0;for(int m=0;m<D;m++)dot+=r[m]*b0[m];
           for(int m=0;m<D;m++){
              double C=0,E=0;
              for(int u=0;u<D;u++){
                 C+=c[k][m][u]*r[u];
                 for(int w=0;w<D;w++)E+=e[k][m][u][w]*r[u]*r[w];
              }
              G[0][k][m]=0.;
              G[1][k][m]=b[k][m]-v.w[k]*r[m];
              G[2][k][m]=2*(C-c0*r[m]/D-v.w[k]*r[m]*t*(1-1./D));
              G[3][k][m]=3*(E-(2*r[m]*dot+t*b0[m])/(D+2)-v.w[k]*r[m]*t*t*(1-3./(D+2)));
              for(int l=1;l<4;l++)V[l][k]+=r[m]*G[l][k][m]/l;
           }
        }
        int f=2*P;
        for(int l=0;l<4;l++)for(int k=0;k<B;k++)for(int m=0;m<=k;m++){
           auto Y=z+h*(f++);
           Y[0]+=v.w[k]*V[l][m];
           double factor=2*(v.q[k]*V[l][m]+v.q[m]*V[l][k]);
           for(int u=0;u<D;u++){
              double g=(factor*r[u]+v.w[k]*G[l][m][u]+v.w[m]*G[l][k][u])/R;
              Y[1+i*D+u]+=g;Y[1+v.j*D+u]-=g;
           }
        }
     }
   }
 }
};
template<int D>void many(int n,int tri,int m,double*x,double*y){
 Work<D>s(n,tri);
 #pragma omp parallel for
 for(int i=0;i<m;i++)s.calc(x+i*(s.h-1),y+i*s.h*F);
}
extern "C" void angular(int d,int n,int tri,int m,double*x,double*y){if (n>128 || n<=0) return; (d==2?many<2>:many<3>)(n,tri,m,x,y);}
