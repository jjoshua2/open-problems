// SPDX-License-Identifier: Apache-2.0
// D4 averages of charge and spin powers in fractional coordinates.
// Multiple displacement fields can share the trigonometric evaluation.
#include <cmath>
constexpr int N=26,M=52;
extern "C" void power_kernel(int batch,int nk,int modes,int nout,
 const double* waves,const int* ids,const double* coef,const double* x,const double* v,
 double* values,double* grad,double* hess,double* deriv){
 for(int r=0;r<batch;r++,x+=M,v+=M,values+=modes,grad+=M*modes,hess+=M*M*nout,deriv+=M*M*nout){
  for(int m=0;m<nk;m++){
   auto k=waves+4*m;
   int id=ids[m];
   double c[N],s[N],d[N],re=0,im=0;
   for(int i=0;i<N;i++){
    const double q=(i<13?1:k[2]),a=k[0]*x[2*i]+k[1]*x[2*i+1];
    c[i]=q*cos(a);s[i]=q*sin(a);re+=c[i];im+=s[i];
    d[i]=k[0]*v[2*i]+k[1]*v[2*i+1];
   }
   double w=k[3]/N;
   values[id]+=w*(re*re+im*im);
   for(int i=0;i<N;i++){
    double b=2*w*(im*c[i]-re*s[i]);
    grad[M*id+2*i]+=b*k[0];grad[M*id+2*i+1]+=b*k[1];
   }
   const int o=nout==1?0:id;
   double t=2*w*coef[id];
   if(t==0.)continue;
   double *H=hess+M*M*o,*D=deriv+M*M*o;
   double A=t*k[0]*k[0],B=t*k[0]*k[1],C=t*k[1]*k[1];
   for(int i=1;i<N;i++)for(int j=0;j<i;j++){
    double f=c[i]*c[j]+s[i]*s[j],g=(c[i]*s[j]-s[i]*c[j])*(d[i]-d[j]);
    int a=2*i*M+2*j,b=2*i*M+2*i,l=2*j*M+2*j;
    auto add=[&](double* T,double z){
      double p=A*z,q=B*z,u=C*z;
      T[a]+=p;T[a+1]+=q;T[a+M]+=q;T[a+M+1]+=u;
      T[b]-=p;T[b+M]-=q;T[b+M+1]-=u;
      T[l]-=p;T[l+M]-=q;T[l+M+1]-=u;
    };
    add(H,f);add(D,g);
   }
  }
  for(int j=0;j<nout;j++)for(int a=1;a<M;a++)for(int b=0;b<a;b++){
    int i=j*M*M+a*M+b,l=j*M*M+b*M+a;
    hess[l]=hess[i];deriv[l]=deriv[i];
  }
 }
}
