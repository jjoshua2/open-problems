// Periodic Gaussian fields, diagonal-free contractions and their coordinate gradients.
#include <cmath>
#include <algorithm>
using namespace std;
constexpr int M=48;
inline double sq(double x){return x*x;}
template<int D> void fields(int n,int u,double L,const double*x,double *out){
 const int stride=n*D+1;
 double k=2*M_PI/L;
 for(int i=0;i<n;i++){
 double t[M]={},s[M][D],c[M][D];int spin[M];
 for(int j=0;j<n;j++)if(j!=i){
 spin[j]=(j<u)!=(i<u);
 for(int a=0;a<D;a++){
 double z=k*(x[i*D+a]-x[j*D+a]);s[j][a]=sin(z)/k;c[j][a]=cos(z);t[j]+=(1-c[j][a])/(k*k);}
 }
 int base=0;
 for(double w:{.48,.68,.95,1.35,2.0}){
 double g[M],b=1/(w*w);
 for(int j=0;j<n;j++)if(j!=i){
 g[j]=exp(-b*t[j]);
 if(j<i){
 double *o=out+(base+spin[j])*stride;*o+=g[j];
 for(int a=0;a<D;a++){double v=-b*s[j][a]*g[j];o[1+i*D+a]+=v;o[1+j*D+a]-=v;}
 }}
 base+=2;
 for(int l=0;l<=2;l++){
 #ifdef COMPACT
 if(l!=1 || base>=44){base+=3;continue;}
 #endif
 // Scalar, vector, traceless symmetric tensor. pp, aa, pa per rank.
 double val[M][D*D],sum[2][D*D]={};int m=l==2?D*D:l==1?D:1;
 for(int j=0;j<n;j++)if(j!=i){
 double *v=val[j];
 if(!l)v[0]=g[j];
 if(l==1)for(int a=0;a<D;a++)v[a]=s[j][a]*g[j];
 if(l==2){
 double z=0;for(int a=0;a<D;a++)z+=sq(s[j][a])/D;
 for(int a=0;a<D;a++)for(int b=0;b<D;b++)v[a*D+b]=g[j]*(s[j][a]*s[j][b]-(a==b?z:0));}
 for(int a=0;a<m;a++)sum[spin[j]][a]+=v[a];
 }
 for(int j=0;j<n;j++)if(j!=i)for(int cross=0;cross<=1;cross++){
 int ch=spin[j];double *o=out+(base+(cross?2:ch))*stride;
 double v[D*D],dot=0;
 for(int a=0;a<m;a++){v[a]=sum[ch^cross][a]-(cross?0:val[j][a]);dot+=v[a]*val[j][a];}
 *o+=dot;
 for(int a=0;a<D;a++){
 double z=0;
 if(l==1)z=v[a];if(l==2)for(int m=0;m<D;m++)z+=2*v[a*D+m]*s[j][m];
 double h=2*(g[j]*c[j][a]*z-b*s[j][a]*dot);
 o[1+i*D+a]+=h;o[1+j*D+a]-=h;
 }}
 base+=3;
 }
 }
 }
}
// Reference checkpoint contraction using the harmonic addition theorem.
// Direct triplets here are a diagnostic, separate from the quadratic field path.
template<int D> void ref(int n,int u,double L,const double*x,double *out,const double*coef,double damp){
 for(int i=0;i<n;i++){
 double r[M]={},v[M][D],g[3][M],dg[3][M];int a[M],m=0;
 for(int j=0;j<n;j++)if(i!=j){
 for(int b=0;b<D;b++){double t=remainder(x[i*D+b]-x[j*D+b],L);v[j][b]=t;r[j]+=t*t;}
 if(r[j]>=L*L/4)continue;
 a[m++]=j;
 double z=1-4*r[j]/(L*L),f=damp?exp(-r[j]/(2*damp*damp)):0;
 for(int e=0;e<3;e++){
 double w=D==3?(.55+.2*e)*L/2:(e==0?1.2:e==1?2.:3.);
 g[e][j]=z*z*z*exp(-r[j]/(2*w*w))*sq(1-f);
 dg[e][j]=-24/(L*L*z)-1/(w*w)+(damp?2*f/(damp*damp*(1-f)):0);
 }}
 for(int p=0;p<m;p++)for(int q=0;q<p;q++){
 int j=a[p],k=a[q],ch=((j<u)!=(i<u))+((k<u)!=(i<u));
 double t=0;for(int b=0;b<D;b++)t+=v[j][b]*v[k][b];
 double A=1,B=t,At=0,Bt=1,Ar=0,Br=0,dt=0,dj=0,dk=0;
 for(int l=1;l<=(D==3?4:6);l++){
 if(l!=5){
 double z=0,hj=0,hk=0;
 for(int e=0;e<3;e++){
 double b=coef[(e*7+l)*3+ch]*g[e][j]*g[e][k];z+=b;hj+=b*dg[e][j];hk+=b*dg[e][k];}
 *out+=z*B;dt+=z*Bt;dj+=hj*B+2*z*Br*r[k];dk+=hk*B+2*z*Br*r[j];}
 double b=D==3?l/(l+1.):1.,c=(1+b)*t,h=b*r[j]*r[k];
 double C=c*B-h*A,Ct=(1+b)*B+c*Bt-h*At,Cr=c*Br-b*A-h*Ar;
 A=B;B=C;At=Bt;Bt=Ct;Ar=Br;Br=Cr;
 }
 for(int b=0;b<D;b++){
 double y=dj*v[j][b]+dt*v[k][b],z=dk*v[k][b]+dt*v[j][b];
 out[1+i*D+b]+=y+z;out[1+j*D+b]-=y;out[1+k*D+b]-=z;}
 }
 }}
extern "C" void compute(int d,int n,int u,double L,int count,double*x,double*out,double*coef,double damp){
 #pragma omp parallel for
 for(int i=0;i<count;i++){
 if(coef)(d==3?ref<3>:ref<2>)(n,u,L,x+i*n*d,out+i*(n*d+1),coef,damp);
 else (d==3?fields<3>:fields<2>)(n,u,L,x+i*n*d,out+i*55*(n*d+1));
 }}
#include <complex>
using C=complex<double>;
// O(N^2) 2D comparison for the original cross-width and many-body extensions.
extern "C" void extension(int n,double L,int count,double *X,double *Y,double *params){
 double w[3]={1.2,2.,3.},sc[3][7];
 for(int b=0;b<3;b++)for(int l=1;l<=6;l++)sc[b][l]=3*exp(-2/sq(w[b]))*pow(2/w[b],l);
 int ms[5]={1,2,3,4,6},a1[5]={1,1,2,2,3},a2[5]={1,2,2,4,3};
 #pragma omp parallel for
 for(int row=0;row<count;row++){
 double*x=X+row*2*n,*o=Y+row*(1+2*n);
 for(int i=0;i<n;i++){
 C T[M][3][7],Z[3][7]={},P[3][7]={},S[3][7],D[3][7]={},r[M];
 int idx[M],m=0;double h[M];
 for(int j=0;j<n;j++)if(i!=j){
 r[j]={remainder(x[i*2]-x[j*2],L),remainder(x[i*2+1]-x[j*2+1],L)};
 double t=norm(r[j]),b=1-4*t/sq(L);if(b<=0)continue;
 idx[m++]=j;h[j]=-24/(sq(L)*b);
 for(int e=0;e<3;e++){
 C z=b*b*b*exp(-t/(2*sq(w[e])));
 T[j][e][0]=z;
 for(int l=1;l<=6;l++){z*=r[j]/w[e];T[j][e][l]=z/sc[e][l];Z[e][l]+=T[j][e][l];}
 }}
 double val=0;int pos=0;
 for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int l:ms){
 double c=params[pos++];val+=c*real(Z[a][l]*conj(Z[b][l]));
 P[a][l]+=c*Z[b][l];P[b][l]+=c*Z[a][l];}
 for(int a=0;a<3;a++){
 for(int l=1;l<=6;l++)S[a][l]=Z[a][l]/sqrt(1+norm(Z[a][l]));
 for(int t=0;t<5;t++){
 int l=a1[t],b=a2[t];double c=params[15+5*a+t];
 auto s=S[a],d=D[a];val+=c*real(s[l]*s[b]*conj(s[l+b]));
 d[l]+=c*conj(s[b])*s[l+b];d[b]+=c*conj(s[l])*s[l+b];d[l+b]+=c*s[l]*s[b];
 double f=params[30+5*a+t];int z=ms[t];val+=f*sq(norm(s[z]));d[z]+=4*f*norm(s[z])*s[z];
 }
 for(int l=1;l<=6;l++){C s=S[a][l],d=D[a][l];P[a][l]+=(d-s*real(d*conj(s)))/sqrt(1+norm(Z[a][l]));}}
 for(int q=0;q<m;q++){
 int j=idx[q];C A[3][7]={};int pos=0;
 for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int l:ms){
 double c=params[pos++];val-=c*real(T[j][a][l]*conj(T[j][b][l]));
 A[a][l]-=c*T[j][b][l];A[b][l]-=c*T[j][a][l];}
 C grad=0;
 for(int a=0;a<3;a++)for(int l=1;l<=6;l++){
 C z=conj(A[a][l]+P[a][l])*T[j][a][l];
 grad+=real(z)*(h[j]-1/sq(w[a]))*r[j]+conj(z*double(l)/r[j]);}
 o[1+2*i]-=real(grad)/n;o[2+2*i]-=imag(grad)/n;
 o[1+2*j]+=real(grad)/n;o[2+2*j]+=imag(grad)/n;
 }
 *o-=val/n;
 }
 }}
// Fast equivalent of ref<2>. The incoming coefficients already include width powers.
extern "C" void fast2(int n,int u,double L,int count,double *X,double *Y,double *coef){
 #pragma omp parallel for
 for(int row=0;row<count;row++){
 double*x=X+row*2*n,*o=Y+row*(1+2*n);
 for(int i=0;i<n;i++){
 int m=0,idx[M],ch[M];C r[M];double z[M],h[M];
 for(int j=0;j<n;j++)if(i!=j){
 r[j]={remainder(x[i*2]-x[j*2],L),remainder(x[i*2+1]-x[j*2+1],L)};
 double b=1-4*norm(r[j])/sq(L);if(b<=0)continue;
 idx[m++]=j;h[j]=-24/(sq(L)*b);z[j]=b*b*b;ch[j]=((i<u)!=(j<u));}
 for(int e=0;e<3;e++){
 C Z[2][7]={},T[M][7];double w=e==0?1.2:e==1?2.:3.;
 for(int q=0;q<m;q++){
 int j=idx[q];C v=z[j]*exp(-norm(r[j])/(2*sq(w)));T[j][0]=v;
 for(int l=1;l<=6;l++){v*=r[j];T[j][l]=v;Z[ch[j]][l]+=v;}}
 for(int q=0;q<m;q++){
 int j=idx[q],s=ch[j];double a=0;C b=0;
 for(int l:{1,2,3,4,6}){
 double *p=coef+(e*7+l)*3;
 C v=conj(p[2*s]*(Z[s][l]-T[j][l])+p[1]*Z[1-s][l]);
 a+=real(v*T[j][l]);b+=double(l)*v*T[j][l-1];}
 *o+=.5*a;
 C grad=a*(h[j]-1/sq(w))*r[j]+conj(b);
 o[1+2*i]+=real(grad);o[2+2*i]+=imag(grad);
 o[1+2*j]-=real(grad);o[2+2*j]-=imag(grad);
 }
 }
 }
 }}
