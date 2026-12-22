// Translation-invariant bond and density harmonics for 64 electrons. Values, Laplacians and gradients.
#include "../lattice/periodic.h"
constexpr int n=64,h=128,sz=h+2;
struct Jet {
 double a,b,g[h];
 void pair(int i,int j,double v,const double*w,double lap,double s){
   a+=v*s;b+=lap*s;
   for(int k=0;k<2;k++){g[2*i+k]+=w[k]*s;g[2*j+k]-=w[k]*s;}
 }
 void norm(const Jet&x,const Jet&y,double f){
   a=f*(sq(x.a)+sq(y.a));b=x.a*x.b+y.a*y.b;
   for(int l=0;l<h;l++){
      g[l]=2*f*(x.a*x.g[l]+y.a*y.g[l]);
      b+=sq(x.g[l])+sq(y.g[l]);
   }
   b*=2*f;
 }
};
static_assert(sizeof(Jet)==sz*sizeof(double));
void compute(const double*x,Jet*o){
 static thread_local Box<2> box(n);
 std::fill_n(o,15,Jet{});
 C rot=polar(1.,pi/6);
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double v[2],r2=box.delta(x+2*i,x+2*j,v);
    if(r2>=3.6*3.6)continue;
    C z=rot*C(v[0],v[1]);double s=(i<32)==(j<32)?1.:-1.;
    for(int m:{2,6}){
       double R=m==2?3.6:3.10,q=1/(R*R),t=1-q*r2;if(t<=0)continue;
       int p=m==2?3:5;
       double peak=R*sqrt(1.*m/(m+2*p));
       double w=pow(t/(1.-q*peak*peak),p)/pow(peak,m);
       double u=-p*q*w/t,b=-(p-1)*q*u/t;
       C P=pow(z,m-1),A=P*z,D=double(m)*rot*P,L=8.*A*((m+1)*u+r2*b);
       C dx=w*D+2*v[0]*u*A,dy=C(0,w)*D+2*v[1]*u*A;
       double gx[]={dx.real(),dy.real()},gy[]={dx.imag(),dy.imag()};
       for(int l=(m==6?4:0);l<(m==6?6:4);l+=2){
          o[l].pair(i,j,w*A.real(),gx,L.real(),l==2?s:1.);
          o[l+1].pair(i,j,w*A.imag(),gy,L.imag(),l==2?s:1.);
       }
    }
 }
 for(int i=0;i<3;i++)o[6+i].norm(o[2*i],o[2*i+1],1./n);
 for(int j=0;j<6;j++){
    double a=2*pi/box.L*(j<3?8:4),k[]={j%3==1?0.:a,(j%3==0?-1.:j%3==1?2.:1.)*a/root3};
    C z[n],rho=0.;
    for(int i=0;i<n;i++){z[i]=(j<3||i<32?1.:-1.)*polar(1.,x[2*i]*k[0]+x[2*i+1]*k[1]);rho+=z[i];}
    Jet&t=o[9+j];t.a=norm(rho)/n;t.b=-2*(sq(k[0])+sq(k[1]))*(t.a-1);
    for(int i=0;i<n;i++)for(int l=0;l<2;l++)t.g[2*i+l]=-2*k[l]/n*imag(z[i]*conj(rho));
 }
}
extern "C" void modes64(int count,double*X,double*Y){
 #pragma omp parallel for
 for(int i=0;i<count;i++)compute(X+i*h,reinterpret_cast<Jet*>(Y+i*sz*15));
}
