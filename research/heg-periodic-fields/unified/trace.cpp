// Evaluate the projected charge+spin correction and its analytic trace.
#include "../wave/layer.cpp"
#include "shells.cpp"
extern "C" void combined(int count,double k,double*x,double*v,double*y){
 #pragma omp parallel for
 for(int i=0;i<count;i++){
   double *z=x+42*i,*p=y+44*i;
   field<3,true>(14,7,k,6,z,v,p);
   double rows[24*43]={};
   powers(1,k,z,rows);
   p[0]+=v[56];
   for(int l=0;l<24;l++){
     double w=v[32+l],*f=rows+43*l;
     int m=1+l%12+(l%12>=6);
     p[0]+=w*f[0];p[1]-=2*k*k*m*w*f[0];
     for(int j=2;j<44;j++)p[j]+=w*f[j-1];
   }
   double a=p[0]/6.,h=1+pow(a,6),b=pow(h,-7./6);
   for(int j=2;j<44;j++){p[1]-=7*pow(a,5)*sq(p[j])/(6*h);p[j]*=b;}
   p[0]*=pow(h,-1./6);p[1]*=b;
 }
}
