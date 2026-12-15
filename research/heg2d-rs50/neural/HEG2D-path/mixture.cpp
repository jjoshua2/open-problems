// SPDX-License-Identifier: Apache-2.0
// Include the common part of the exact density, then three final maps.
#include "direct_weight.cpp"
static double path_log(const double*original,double beta,int nsteps,double strength,double left,double right){
 double x[m],v[m]={},w=0;
 std::copy(original,original+m,x);
 for(int k=0;k<nsteps;k++){
   double h[m*m]={},d[m*m]={},g[m]={},U;
   scaled(beta,1,x,v,&U,g,h,d);
   w-=4*(k?right/(nsteps-1):left)*U;
   for(double &r:h)r*=strength;
   for(double &r:g)r*=strength;
   w+=step(x,g,h);
 }
 return w;
}
extern "C" double blend(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,double alpha,const double*offset,int mode){
 double x[m];
 double raw=common(input,nk,nt,K,terms,coeff,amp,x);
 double a=path_log(x,1,3,1,alpha,0);
 double b=path_log(x,2,8,1.5,offset[0],offset[1])-offset[2];
 double c=path_log(x,2.5,12,1.5,offset[3],offset[4])-offset[5];
 double mx=std::max(a,std::max(b,c));
 if(mode==1)return raw+b+offset[2];
 if(mode==2)return raw+c+offset[5];
 return raw+mx+std::log(std::exp(a-mx)+std::exp(b-mx)+std::exp(c-mx));
}
