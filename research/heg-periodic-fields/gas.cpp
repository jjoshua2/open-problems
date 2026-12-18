// Periodic closed-shell SJB sampler. Coordinates in rs units, energy in microhartree/e.
#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
#include <random>
#include <complex>
using namespace std;
using C=complex<double>;
constexpr int M=48,H=2*M+4;
constexpr double pi=M_PI;
inline double sq(double x){return x*x;}
#include "correction.h"
struct Wave{int a[3]; int m; double k[3],v;};
template<int D> struct Gas {
 const double *trial=nullptr; const double *spec=nullptr;
 int n,u,h; double L,r,k,alpha,bg; double p[4],f[2][2][9]={};
 vector<Wave> waves; int low;
 Gas(int N,int U,double R,const double* params):n(N),u(U),h(n*D),r(R){
 L=pow(n*(D==3?4*pi/3:pi),1./D); k=2*pi/L; alpha=3.2/L;
 double vol=pow(L,D);
 bg=-n*alpha/sqrt(pi)-n*n*(D==3?pi/(2*alpha*alpha):sqrt(pi)/alpha)/vol;
 for(int a=0;a<=6;a++)for(int b=-6;b<=6;b++)for(int c=D==3?-6:0;c<=(D==3?6:0);c++){
 int m=a*a+b*b+c*c;
 if((!a&&(b<0||(!b&&c<=0)))||m>36) continue;
 double q=k*sqrt(m),z=q/(2*alpha);
 waves.push_back({{a,b,c},m,{a*k,b*k,c*k},(D==3?4*pi*exp(-z*z)/(q*q):2*pi*erfc(z)/q)/vol});
 }
 stable_sort(waves.begin(),waves.end(),[](auto a, auto b){return a.m<b.m;});
 low=0;for(auto w:waves)if(w.m<=(D==3?4:5))low++;
 for(int s=0;s<2;s++)for(int e=0;e<2;e++){
 auto a=f[s][e];for(int j=0;j<8;j++){int l=j+(!e&&j>0);a[l]=params[(e*2+s)*8+j]*pow(r,l+3);}
 if(!e)a[1]=(3*sq(L/2)*a[0]-r/(D-1.+2*(s==0)))/pow(L/2,3);
 }
 copy(params+32,params+36,p);
 }
 double potential(const double *x){
 double v=bg;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
 double d[3]={};for(int a=0;a<D;a++){double z=x[D*i+a]-x[D*j+a];d[a]=z-L*nearbyint(z/L);}
 for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int c=D==3?-2:0;c<=(D==3?2:0);c++){
 double q=sq(d[0]+L*a)+sq(d[1]+L*b)+sq(d[2]+L*c);
 if(q>0&&q<sq(1.9*L)){double t=sqrt(q);v+=(i==j?.5:1.)*erfc(alpha*t)/t;}
 }}
 return v;
 }
 double eval(const double *x,double *g,double *out=nullptr){
 double A[H][H],B[H]={},y[H],gy[H],J=0,lap=0,V=0,sgn=1;
 copy(x,x+h,y);fill(g,g+h,0.);
 for(int a=0;a<h;a++){fill(A[a],A[a]+h,0.);A[a][a]=1;}
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
 double d[D],z=0;for(int a=0;a<D;a++){double v=x[i*D+a]-x[j*D+a];d[a]=v-L*nearbyint(v/L);z+=sq(d[a]);}
 if(z>=sq(L/2))continue;
 double t=sqrt(z),b=t-L/2;
 for(int e=0;e<2;e++){
 auto c=f[(i>=u)!=(j>=u)][e];double P=0,Q=0,R=0;
 for(int l=8;l>=0;l--){R=R*t+2*Q;Q=Q*t+P;P=P*t+c[l];}
 R=b*(6*P+b*(6*Q+b*R));Q=b*b*(3*P+b*Q)/t;P*=b*b*b;
 if(!e){J+=P;lap+=2*(R+(D-1)*Q);}
 for(int a=0;a<D;a++){
 int I=i*D+a,K=j*D+a;
 if(!e){g[I]+=Q*d[a];g[K]-=Q*d[a];continue;}
 y[I]+=P*d[a];y[K]-=P*d[a];double l=2*(R+(D+1)*Q)*d[a];B[I]+=l;B[K]-=l;
 for(int b=0;b<D;b++){double v=(a==b?P:0)+Q*d[a]*d[b];
 A[I][i*D+b]+=v;A[I][j*D+b]-=v;A[K][i*D+b]-=v;A[K][j*D+b]+=v;}
 }
 }}
 C T[M][D][13];
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){
 auto t=T[i][a]+6;t[0]=1;t[1]=polar(1.,k*x[i*D+a]);t[-1]=conj(t[1]);
 for(int j=2;j<=((out||spec)?6:2);j++){t[j]=t[j-1]*t[1];t[-j]=conj(t[j]);}}
 double R=0,dR[H]={},lapR=0;
 int shell=-1,last=0;
 for(int w=0;w<((out||spec)?(int)waves.size():low);w++){
 auto &v=waves[w];C rho=0,Z[M];
 for(int i=0;i<n;i++){C z=T[i][0][6+v.a[0]]*T[i][1][6+v.a[1]];if(D==3)z*=T[i][2][6+v.a[2]];rho+=z;Z[i]=z;}
 if(out)V+=v.v*norm(rho);
 if(spec&&v.m*k*k<=36){
 double a=spec[v.m+1],h=a*(norm(rho)-n);
 R+=h; lapR-=2*h*v.m*k*k;
 for(int i=0;i<n;i++){
 double b=-2*a*imag(Z[i]*conj(rho));
 for(int j=0;j<D;j++)dR[D*i+j]+=b*v.k[j];
 }}
 if(w>=low)continue;
 if(last!=v.m){last=v.m;shell++;}
 double t=p[shell]*(norm(rho)-n);J+=t;lap-=2*t*v.m*k*k;
 for(int i=0;i<n;i++){double l=-2*p[shell]*imag(Z[i]*conj(rho));for(int a=0;a<D;a++)g[D*i+a]+=l*v.k[a];}
 }
 for(int off:{0,u}){
 int m=off==0?u:n-u;if(!m)continue;
 double W[M][M*2],F[M][M],G[H][M];
 for(int i=0;i<m;i++){
 W[i][0]=1;fill(W[i]+m,W[i]+2*m,0.);W[i][m+i]=1;
 for(int l=0;l<m/2;l++){
 double t=0;for(int a=0;a<D;a++)t+=y[(i+off)*D+a]*waves[l].k[a];
 F[i][2*l+1]=W[i][2*l+1]=cos(t);F[i][2*l+2]=W[i][2*l+2]=sin(t);
 }}
 for(int i=0;i<m;i++){
 int q=i;for(int j=i+1;j<m;j++)if(abs(W[j][i])>abs(W[q][i]))q=j;
 if(q!=i){sgn=-sgn;swap_ranges(W[i]+i,W[i]+2*m,W[q]+i);}
 double t=W[i][i];sgn*=copysign(1.,t);J+=log(abs(t));
 for(int a=i+1;a<2*m;a++)W[i][a]/=t;
 for(int j=0;j<m;j++)if(i!=j){double b=W[j][i];for(int a=i+1;a<2*m;a++)W[j][a]-=b*W[i][a];}
 }
 for(int i=0;i<m;i++)for(int a=0;a<D;a++){
 int I=(i+off)*D+a;
 for(int j=out?0:i;j<(out?m:i+1);j++){
 double s=0;for(int l=0;l<m/2;l++){int c=2*l+1;s+=waves[l].k[a]*(F[i][c]*W[c+1][j+m]-F[i][c+1]*W[c][j+m]);}
 G[i*D+a][j]=s;
 }
 gy[I]=G[i*D+a][i];for(int b=0;b<h;b++)g[b]+=gy[I]*A[I][b];
 }
 if(out)for(int i=0;i<m;i++)for(int a=0;a<D;a++){
 int I=(i+off)*D+a;lap+=gy[I]*B[I];
 for(int j=0;j<=i;j++)for(int b=0;b<D;b++){
 int K=(j+off)*D+b;double t=-G[i*D+a][j]*G[j*D+b][i];
 if(i==j)for(int l=0;l<m/2;l++){int c=2*l+1;t-=waves[l].k[a]*waves[l].k[b]*(F[i][c]*W[c][i+m]+F[i][c+1]*W[c+1][i+m]);}
 double dot=0;for(int c=0;c<h;c++)dot+=A[I][c]*A[K][c];
 lap+=(i==j?1:2)*t*dot;
 }}
 }
 if(spec){
 double a=spec[0],z=tanh(a*(R-spec[1])),f=a*(1-z*z);
 J+=z;lap+=f*lapR;
 for(int i=0;i<h;i++){g[i]+=f*dR[i];lap-=2*z*a*f*sq(dR[i]);}
 }
 if(trial)J+=correction<D>(n,u,k,x,trial,g,lap,out!=nullptr);
 if(out){
 double gg=0;for(int a=0;a<h;a++)gg+=sq(g[a]);
 out[0]=J;out[1]=sgn;out[2]=lap;out[3]=gg;out[4]=V+potential(x);
 out[5]=1e6/n*((out[4]/r)-.5*(lap+gg)/sq(r));}
 if(out)for(int pop:{u,n-u})if(((pop/2)*(pop/2-1)/2)%2)out[1]*=-1;
 return J;
 }
 void chain(int seed,int burn,int count,int thin,double step,double scale,double *out){
 mt19937_64 rng(seed);normal_distribution<> noise;uniform_real_distribution<> uni;
 double x[H],z[H],g[H],q[H],dx[H];int acc=0;
 for(int j=0;j<h;j++)x[j]=scale*L*(uni(rng)-.5);
 double l=eval(x,g);
 for(int it=-burn;it<count*thin;it++){
 bool rw=(it<0 ? it%4==0 : uni(rng)<.03); double s=step*(rw?.42:it<-burn*3/4?.25:it<-burn/2?.55:1.); double drift=rw?0:s;
 for(int j=0;j<h;j++){dx[j]=s*(noise(rng)+drift*clamp(g[j],-2./s,2./s));z[j]=remainder(x[j]+dx[j],L);}
 double v=eval(z,q),ratio=2*(v-l);
 for(int j=0;j<h;j++)ratio+=.5*(sq(dx[j]/s-drift*clamp(g[j],-2./s,2./s))-sq(dx[j]/s+drift*clamp(q[j],-2./s,2./s)));
 if(log(uni(rng))<ratio){copy(z,z+h,x);copy(q,q+h,g);l=v;acc+=it>=0;}
 if(it>=0&&it%thin==thin-1){eval(x,g,out);out[6]=double(acc)/(it+1);copy(x,x+h,out+7);out+=h+7;}
 }}
};
template<int D> void run(int n,int u,double r,double*p,int seed,int chains,int burn,int count,int thin,double step,double *x,double*out,double*trial,double*spec){
 Gas<D> gas(n,u,r,p);gas.trial=trial;gas.spec=spec;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<chains;i++){
 if(x){double g[H];gas.eval(x+i*n*D,g,out+i*(6+n*D));copy(g,g+n*D,out+i*(6+n*D)+6);}
 else gas.chain(seed+i,burn,count,thin,step,i%2?.14:1.,out+i*count*(n*D+7));}
}
extern "C" void sample(int d,int n,int u,double r,double*p,int seed,int chains,int burn,int count,int thin,double step,double *x,double*out,double*trial,double*spec){
 (d==3?run<3>:run<2>)(n,u,r,p,seed,chains,burn,count,thin,step,x,out,trial,spec);
}
extern "C" void layer(int d,int n,int u,double L,int count,double*x,double*p,double*out){
 for(int i=0;i<count;i++){
 double *y=out+(2+n*d)*i;
 fill(y,y+2+n*d,0.);
 y[0]=(d==3?correction<3>:correction<2>)(n,u,2*M_PI/L,x+i*n*d,p,y+2,y[1],true);
 }}
