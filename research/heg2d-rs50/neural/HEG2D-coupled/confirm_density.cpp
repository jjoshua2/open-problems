// SPDX-License-Identifier: Apache-2.0
#include "density.cpp"
extern "C" double contrast_log(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,const double*a,const double*p,const double*pair,double ang,double offset){
 double x[m],v[m]={};
 double base=baseline(input,nk,nt,K,terms,coeff,amp,a,x),extra=0;
 const double widths[]={.65,1.,1.6,2.5,4.,6.5};
 for(int j=0;j<3;j++){
   double h[m*m]={},g[m]={};
   for(int i=0;i<6;i++){
      double H[m*m]={},D[m*m]={},G[m]={},U;
      scaled(widths[i],1,x,v,&U,G,H,D);
      if(!j)extra+=2*pair[i]*(U-2*pi+13);
      for(int r=0;r<m*m;r++)h[r]+=p[i]*H[r]/3;
      for(int r=0;r<m;r++)g[r]+=p[i]*G[r]/3;
   }
   if(!j)for(double r:g)extra+=2*ang*4096*9*r*r;
   extra+=step(x,g,h);
 }
 extra-=offset;
 return base+std::max(0.,extra)+std::log1p(std::exp(-std::abs(extra)));
}
