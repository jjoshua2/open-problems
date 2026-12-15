// SPDX-License-Identifier: Apache-2.0
// Density in the original sampling coordinates. The final flag selects a bridge.
#include "density.cpp"
#include "trail.cpp"
extern "C" double contrast_log(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,const double*a,const double*p,const double*pair,double ang,double bridge){
    double x[m],v[m]={},par[12];
    for(int i=0;i<6;i++){par[i]=p[i];par[i+6]=pair[i];}
    double base=baseline(input,nk,nt,K,terms,coeff,amp,a,x);
    auto layer=[&](int steps) {
        double extra=0;
        for(int j=0;j<steps;j++) {
            double P=0,B[m]={},g[m]={},H[m*m]={},D[m*m]={};
            trail(1,x,v,par,&P,B,g,H,D);
            if(!j) {
                extra+=2*P;
                for(double r:g)extra+=2*ang*4096*r*r;
            }
            for(double &r:g)r/=steps;
            for(double &r:H)r/=steps;
            extra+=step(x,g,H);
        }
        return extra;
    };
    base+=layer(3);
    double l=layer(5);
    return base+(bridge?std::log1p(std::exp(l+25.57)):l);
}
