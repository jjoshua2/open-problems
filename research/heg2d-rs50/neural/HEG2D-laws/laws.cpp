// SPDX-License-Identifier: Apache-2.0
// Analytic gradients of the Ewald interpolant and of log det(I+h dD).
#include "grid.cpp"
static int basis(double x,double *c,double *d){
    int a=weights(x,c);
    double t=256*std::abs(x)-a+3;
    constexpr double q[]={-1./5040,1./720,-1./240,1./144,-1./144,1./240,-1./720,1./5040};
    for(int i=0;i<8;i++){
        double v=1,g=0;
        for(int j=0;j<8;j++)if(i!=j){g=g*(t-j)+v;v*=t-j;}
        d[i]=g*q[i]*std::copysign(256.,x);
    }
    return a;
}
// Outputs three versions of total pair energy, in inverse box lengths.
extern "C" void potentials(int n,const double* table,const double*x,double alpha,double*f,double*g){
    for(int a=0;a<n;a++,x+=52,f+=3,g+=156){
        for(int i=2;i<52;i+=2)for(int j=0;j<i;j+=2){
            double u=x[i]-x[j],v=x[i+1]-x[j+1];
            u-=std::nearbyint(u);v-=std::nearbyint(v);
            double c[8],d[8],cx[8],dy[8];
            int ix=basis(u,c,cx),iy=basis(v,d,dy);
            double s=0,X=0,Y=0;
            for(int k=0;k<8;k++){
                double b=0,t=0;
                for(int l=0;l<8;l++){
                    double r=table[(ix+k)*136+iy+l];
                    b+=d[l]*r;t+=dy[l]*r;
                }
                s+=c[k]*b;X+=cx[k]*b;Y+=c[k]*t;
            }
            double radius=std::hypot(u,v);
            for(int l=0;l<3;l++){
                double b=l?alpha/l:0.; // l=0 selects bare 1/r below
                double val=l==0?1./radius:std::erf(b*radius)/radius;
                double slope=((l==0?0.:1.1283791670955126*b*std::exp(-b*b*radius*radius))-val)/(radius*radius);
                f[l]+=val+s;
                g[l*52+i]+=X+u*slope;g[l*52+i+1]+=Y+v*slope;
                g[l*52+j]-=X+u*slope;g[l*52+j+1]-=Y+v*slope;
            }
        }
    }
}
extern "C" void slope(int n,const double*x,const double*p,const double*A,double*grad){
    constexpr double pi=3.14159265358979323846;
    const double widths[]={.65,1.,1.6,2.5,4.,6.5};
    for(int a=0;a<n;a++,x+=52,A+=52*52,grad+=52){
        for(int i=2;i<52;i+=2)for(int j=0;j<i;j+=2){
            double u=x[i]-x[j],v=x[i+1]-x[j+1];
            u-=std::nearbyint(u);v-=std::nearbyint(v);
            auto el=[&](int k,int l){
                return A[(i+k)*52+i+l]+A[(j+k)*52+j+l]-A[(i+k)*52+j+l]-A[(j+k)*52+i+l];
            };
            double xx=el(0,0),xy=.5*(el(0,1)+el(1,0)),yy=el(1,1);
            for(int k=-1;k<=1;k++)for(int l=-1;l<=1;l++){
                double r=u+k,t=v+l,z=r*r+t*t;
                double dc=0,dd=0;
                if(4*pi*pi*.65*z>45)continue;
                for(int m=0;m<6;m++){
                    double b=4*pi*pi*widths[m];
                    if(b*z>45)break;
                    double h=pi/78*b*p[m]*std::exp(-b*z);
                    dc+=h;dd-=2*b*h;
                }
                double X=xx*r+xy*t,Y=xy*r+yy*t;
                double factor=dc*(xx+yy)+dd*(X*r+Y*t);
                double h=factor*r+2*dc*X,q=factor*t+2*dc*Y;
                grad[i]+=h;grad[i+1]+=q;grad[j]-=h;grad[j+1]-=q;
            }
        }
    }
}
