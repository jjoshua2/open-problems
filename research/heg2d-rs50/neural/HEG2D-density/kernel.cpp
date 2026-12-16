// SPDX-License-Identifier: Apache-2.0
// Derivative of the periodic Ewald interpolant. Adapted from HEG2D-laws/laws.cpp.
#include "gridn.cpp"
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
extern "C" void potentials(int n,int N,const double* table,const double*x,double alpha,double*f,double*g){
    for(int a=0;a<n;a++,x+=(2*N),f+=3,g+=6*N){
        for(int i=2;i<(2*N);i+=2)for(int j=0;j<i;j+=2){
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
                g[l*(2*N)+i]+=X+u*slope;g[l*(2*N)+i+1]+=Y+v*slope;
                g[l*(2*N)+j]-=X+u*slope;g[l*(2*N)+j+1]-=Y+v*slope;
            }
        }
    }
}
