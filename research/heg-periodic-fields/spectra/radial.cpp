// Pair fields h=s f(t). Output sum over distinct labels and its particle derivatives.
#include "../lattice/periodic.h"
template<int D,bool TRI=false> void evaluate(const double*x,int n,double k,int m,const double*spec,double*y){
    const int h=1+D*n;
    struct Edge{int i,j;double s[D],d[D],t,dxy;};
    static thread_local vector<Edge> edges;edges.clear();
    constexpr int M=TRI?3:D;
    const double u[3][2]={{sqrt(.75),-.5},{0,1},{sqrt(.75),.5}};
    double cs[128][M],sn[128][M];
    for(int i=0;i<n;i++)for(int a=0;a<M;a++){
       double p;
       if constexpr(TRI)p=u[a][0]*x[2*i]+u[a][1]*x[2*i+1];
       else p=x[i*D+a];
       cs[i][a]=cos(k*p);sn[i][a]=sin(k*p);
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        Edge e{};e.i=i;e.j=j;double t=0.;
        for(int a=0;a<M;a++){
            double c=cs[i][a]*cs[j][a]+sn[i][a]*sn[j][a],b=sn[i][a]*cs[j][a]-sn[j][a]*cs[i][a];
            double v=1-c,w=1+v/3+2*v*v/15;
            t+=v*(1+v/6+2*v*v/45);double h=b*w/k,H=c*w+b*b*(1./3+4*v/15);
            if constexpr(TRI){
               for(int r=0;r<2;r++){e.s[r]+=2./3*h*u[a][r];e.d[r]+=2./3*H*sq(u[a][r]);}
               e.dxy+=2./3*H*u[a][0]*u[a][1];
            }else{e.s[a]=h;e.d[a]=H;}
        }
        if constexpr(TRI)t*=2./3;
        e.t=t/(k*k);edges.push_back(e);
    }
    for(int l=0;l<m;l++,y+=h,spec+=4){
        double b=spec[0],z=spec[1]>0?-2/sq(spec[1]):0.,eps=spec[2];
        double G[128][D]={},f[8192],df[8192];int id=0;
        fill_n(y,h,0.);
        for(auto&e:edges){
            double v=z==0.?1.:exp(z*e.t),dv=z;
            if(b>=0){
                double r=sqrt(2*e.t+eps*eps),u=1/(1+b*r);
                v*=sq((1+b)*u)/r;dv-=1/(r*r)+2*b*u/r;
            }
            if(spec[3] && (e.i<n/2)!=(e.j<n/2))v=-v;
            f[id]=v;df[id++]=v*dv;
            for(int a=0;a<D;a++){
                double q=e.s[a]*v;
                G[e.i][a]+=q;G[e.j][a]-=q;y[0]-=2*q*q;
            }
        }
        for(int i=0;i<n;i++)for(int a=0;a<D;a++)y[0]+=sq(G[i][a]);
        id=0;
        for(auto&e:edges){
            double A[D],dot=0;
            for(int a=0;a<D;a++){
                A[a]=G[e.i][a]-G[e.j][a]-2*e.s[a]*f[id];dot+=A[a]*e.s[a];
            }
            for(int a=0;a<D;a++){
                double q=2*(f[id]*A[a]*e.d[a]+df[id]*dot*e.s[a]);
                if constexpr(TRI)q+=2*f[id]*e.dxy*A[1-a];
                y[1+e.i*D+a]+=q;y[1+e.j*D+a]-=q;
            }
            id++;
        }
    }
}
extern "C" void radial(int d,int n,int m,int l,const double*spec,const double*x,double*y){
    double k=2*pi/pow(n*(d==2?pi:4*pi/3),1./d);
    #pragma omp parallel for
    for(int i=0;i<m;i++)(d==2?evaluate<2>:evaluate<3>)(x+d*n*i,n,k,l,spec,y+l*(1+d*n)*i);
}

extern "C" void triangle(int d,int n,int m,int l,const double*spec,const double*x,double*y){
    double k=4*pi/(root3*sqrt(2*n*pi/root3));
    #pragma omp parallel for
    for(int i=0;i<m;i++)evaluate<2,true>(x+d*n*i,n,k,l,spec,y+l*(1+d*n)*i);
}
