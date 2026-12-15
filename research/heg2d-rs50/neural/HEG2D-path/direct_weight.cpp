// SPDX-License-Identifier: Apache-2.0
#include <cmath>
#include <complex>
#include <algorithm>
#include "gaussian.cpp"
extern "C" void scaled(double,int,const double*,const double*,double*,double*,double*,double*);
using C=std::complex<double>;
// Cholesky using only the lower triangle.
static double step(double*x,const double *g,double*h){
 double logj=0;
 for(int i=0;i<m;i++){
   double* row=h+i*m;
   row[i]+=1;
   for(int j=0;j<=i;j++){
     double dot=0;const double* q=h+j*m;
     for(int k=0;k<j;k++)dot+=row[k]*q[k];
     if(j==i){ double r=row[i]-dot; if(!(r>0))return NAN;logj+=std::log(r);row[i]=1/std::sqrt(r); }
     else row[j]=(row[j]-dot)*q[j];
   }
   x[i]+=g[i];
 }
 return logj;
}
extern "C" double common(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,double *x){
 double logj=0;
 std::copy(input,input+m,x);
 for(int it=0;it<18;it++){
   double h[m*m]={},g[m]={};
   C z[128][n],r[128]={};
   for(int a=0;a<nk;a++){
     for(int i=0;i<n;i++){
       double u=K[2*a]*x[2*i]+K[2*a+1]*x[2*i+1];
       z[a][i]=C(cos(u),sin(u))/sqrt(26.);
       r[a]+=z[a][i];
     }
   }
   for(int t=0;t<nt;t++){
     auto q=terms+3*t;
     if(!it)logj+=amp[t]*(r[q[0]]*r[q[1]]*r[q[2]]).real();
     if(coeff[t]==0)continue;
     for(int k=0;k<3;k++){
       int a=q[k],b=q[(k+1)%3],c=q[(k+2)%3];
       auto A=K+2*a,B=K+2*b;
       C p=coeff[t]*r[c],R=p*r[b];
       for(int i=0;i<n;i++){
         C value=z[a][i]*R;
         for(int u=0;u<2;u++){
           g[2*i+u]-=value.imag()*A[u];
           for(int j=0;j<=u;j++)h[(2*i+u)*m+2*i+j]-=value.real()*A[u]*A[j];
         }
         C l=z[a][i]*p, l2=z[b][i]*p;
         for(int j=0;j<=i;j++){
           double f=(l*z[b][j]).real(),e=(l2*z[a][j]).real();
           auto dest=h+2*i*m+2*j;
           dest[0]-=(e+f)*A[0]*B[0];
           dest[1]-=f*A[0]*B[1]+e*A[1]*B[0];
           dest[m]-=f*A[1]*B[0]+e*A[0]*B[1];
           dest[m+1]-=(e+f)*A[1]*B[1];
         }
       }
     }
   }
   logj+=step(x,g,h);
 }
 return logj;
}
extern "C" double add_weight(const double*input,int nk,int nt,const double*K,const int*terms,
 const double*coeff,const double*amp,double alpha){
 double x[m],v[m]={};
 double logj=common(input,nk,nt,K,terms,coeff,amp,x);
 for(int k=0;k<3;k++){
   double h[m*m]={},d[m*m]={},g[m]={},U;
   gauss(1,x,v,&U,g,h,d);
   if(!k)logj-=4*alpha*U;
   logj+=step(x,g,h);
 }
 return logj;
}
