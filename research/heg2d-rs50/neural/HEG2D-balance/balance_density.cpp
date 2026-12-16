// SPDX-License-Identifier: Apache-2.0
// Density in the original sampling coordinates. The final flag selects a bridge.
#include "density.cpp"
#include "trail.cpp"
#include "laws.cpp"
extern "C" double contrast_log(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,const double*a,const double*p,const double*pair,double ang,double bridge,const double*table,double tau,double L){
    double x[m],v[m]={},par[12];
    for(int i=0;i<6;i++){par[i]=p[i];par[i+6]=pair[i];}
    double base=baseline(input,nk,nt,K,terms,coeff,amp,a,x);
    auto layer=[&](int steps) {
        double extra=0;
        const double duration=steps==8 ? 1.6 : 1.;
        for(int j=0;j<steps;j++) {
            double P=0,B[m]={},g[m]={},H[m*m]={},D[m*m]={};
            trail(1,x,v,par,&P,B,g,H,D);
            if(!j) {
                if(steps==3) extra+=2*P;
                else {
                    double F[3]={},B[156]={};
                    potentials(1,table,x,L/(2*std::sqrt(tau)),F,B);
                    extra-=duration*2*tau*F[2]/L;
                }
                for(double r:g)extra+=duration*2*ang*4096*r*r;
            }
            for(double &r:g)r/=(steps==8?5:steps);
            for(double &r:H)r/=(steps==8?5:steps);
            extra+=step(x,g,H);
        }
        return extra;
    };
    base+=layer(3);
    if(bridge==2.)return base+std::log1p(std::exp(layer(8)+16.26));
    double l=layer(5);
    return base+(bridge?std::log1p(std::exp(l+10.295)):l);
}
