// 26 electrons at rs 50 (upstream #15): five nested inverse flows (Gaussian pair fields, a triad field, a spin-density field), their
// amplitudes, and a Slater-Jastrow-backflow core with small networks. Box units. Every inverse step is solved to 1e-14 for the value;
// its first and second derivatives follow from the implicit function.
#define DIM 2
#include <type_traits>
#include "hv.hpp"
struct Tri{int nm,nt;double q[200][2],sg[200][26];int ix[3][2100];double w[2100];};
struct Par{double L;double M4[6],M3[6],P3[6],sq3;double A0,A1,C0,C1;int nq;double fq[64][2];int nabc;int abc[3][44];double fw[44];
  int ng;double g[64][2],pv[64][2],pr[64],ps[64];double uc[2][9],ec[2][8],p16,w[12][64],bb[64],a[64],bc[6][9],theta[6][6],proj[12][8],bias[8];
  double time,len,al;int nl;double lq[64][2],lw[64];double kv[6][2];Tri t0,t1;} par;
struct H{vd v,x,y,xx,xy,yy;};
IN H operator+(H a,const H&b){a.v+=b.v;a.x+=b.x;a.y+=b.y;a.xx+=b.xx;a.xy+=b.xy;a.yy+=b.yy;return a;} IN H operator*(H a,double s){a.v*=s;a.x*=s;a.y*=s;a.xx*=s;a.xy*=s;a.yy*=s;return a;}
IN H operator+(H a,double s){a.v+=s;return a;} IN H operator-(const H&a,const H&b){return a+b*(-1.);}
IN H operator*(const H&a,const H&b){return H{a.v*b.v,a.x*b.v+a.v*b.x,a.y*b.v+a.v*b.y,a.xx*b.v+2*a.x*b.x+a.v*b.xx,a.xy*b.v+a.x*b.y+a.y*b.x+a.v*b.xy,a.yy*b.v+2*a.y*b.y+a.v*b.yy};}
IN H fun(const H&a,vd f,vd f1,vd f2){return H{f,f1*a.x,f1*a.y,f1*a.xx+f2*a.x*a.x,f1*a.xy+f2*a.x*a.y,f1*a.yy+f2*a.y*a.y};}
IN H sel(__mmask8 m,const H&a,const H&b){return H{sel(m,a.v,b.v),sel(m,a.x,b.x),sel(m,a.y,b.y),sel(m,a.xx,b.xx),sel(m,a.xy,b.xy),sel(m,a.yy,b.yy)};}
IN vd val(const H&a){return a.v;} IN void cst(H&r,double s){r=H{V(s),V(0),V(0),V(0),V(0),V(0)};} IN void var(H&r,vd d,int k){cst(r,0);r.v=d;(k?r.y:r.x)=V(1);}
IN H Exp(const H&a){vd e=vexp(a.v);return fun(a,e,e,e);} IN H Sqrt(const H&a){vd s=vsqrt(a.v),i=1/s;return fun(a,s,.5*i,-.25*i*i*i);} IN H Inv(const H&a){vd i=1/a.v;return fun(a,i,-i*i,2*i*i*i);}
IN H Sin(const H&a){vd s=vsin(a.v),c=vcos(a.v);return fun(a,s,c,-s);}
IN vd verfc(vd a){return (vd)_ZGVeN8v_erfc((__m512d)a);} extern "C" __m512d _ZGVeN8v_erf(__m512d); IN vd verf(vd a){return (vd)_ZGVeN8v_erf((__m512d)a);}
IN vd Erf(vd a){return verf(a);} IN vd Erfc(vd a){return verfc(a);}
IN H Erf(const H&a){vd e=M_2_SQRTPI*vexp(-a.v*a.v);return fun(a,verf(a.v),e,-2*a.v*e);} IN H Erfc(const H&a){vd e=-M_2_SQRTPI*vexp(-a.v*a.v);return fun(a,verfc(a.v),e,-2*a.v*e);}

IN vd Six0(vd){return V(0);} IN H Six0(const H&){H a;cst(a,0);return a;}
typedef std::pair<int,int> II;constexpr int PK=328/8,NPR=325,NA=56;static int PI_[328],PJ_[328];static const double BE[6]={.65,1.,1.6,2.5,4.,6.5};
IN double Log(double a){return log(fabs(a));} IN void cst0(double&a,double v){a=v;} IN void cst0(J&a,double v){zero(a);a.v=v;}
IN vd msum(vd a,int n){if(n<8)a=(vd)_mm512_maskz_mov_pd((1<<n)-1,(__m512d)a);return a;}
// K functions of the pair displacement (dx,dy), evaluated for all pairs and handed over as scalars of type S
template<int K,class S,class F,class G> static void pairs(const S (*z)[2],bool mini,F f,G sink){constexpr bool jet=!std::is_same_v<S,double>;typedef std::conditional_t<jet,H,vd> Q;AL double dx[8],dy[8];
  for(int p=0;p<PK;p++){for(int q=0;q<8;q++){int e=std::min(8*p+q,NPR-1);dx[q]=val(z[PI_[e]][0])-val(z[PJ_[e]][0]);dy[q]=val(z[PI_[e]][1])-val(z[PJ_[e]][1]);}
    vd vx=vload(dx),vy=vload(dy);if(mini){vx-=vround(vx);vy-=vround(vy);}Q X,Y,o[K];var(X,vx,0);var(Y,vy,1);f(X,Y,o);
    if constexpr(!jet){AL double v[K][8];for(int k=0;k<K;k++)vstore(v[k],o[k]);for(int q=0;q<8&&8*p+q<NPR;q++){double u[K];for(int k=0;k<K;k++)u[k]=v[k][q];sink(PI_[8*p+q],PJ_[8*p+q],u);}}
    else for(int q=0;q<8&&8*p+q<NPR;q++){int i=PI_[8*p+q],j=PJ_[8*p+q];J ex=z[i][0]-z[j][0],ey=z[i][1]-z[j][1];double xx=dot(ex.g,ex.g),xy=dot(ex.g,ey.g),yy=dot(ey.g,ey.g);J u[K];
      for(int k=0;k<K;k++){const H&h=o[k];double a=h.x[q],b=h.y[q];u[k].v=h.v[q];u[k].l=a*ex.l+b*ey.l+h.xx[q]*xx+2*h.xy[q]*xy+h.yy[q]*yy;LP u[k].g[q]=a*ex.g[q]+b*ey.g[q];}sink(i,j,u);}}}
// theta sums over three images: Z = sum w, R = sum w r, w = exp(-a r^2)
IN void theta(vd d,double a,vd&Z,vd&R){Z=R=V(0);for(int m=-1;m<=1;m++){vd r=d+(double)m,w=vexp(r*r*(-a));Z+=w;R+=w*r;}}
IN void theta(const H&d,double a,H&Z,H&R){vd s0=V(0),s1=s0,s2=s0,s3=s0;for(int m=-1;m<=1;m++){vd r=d.v+(double)m,w=vexp(r*r*(-a));s0+=w;w*=r;s1+=w;w*=r;s2+=w;s3+=w*r;}
  Z=fun(d,s0,-2*a*s1,-2*a*s0+4*a*a*s2);R=fun(d,s1,s0-2*a*s2,-6*a*s1+4*a*a*s3);}
// exponentials of the six widths from one: beta = .05 (13,20,32,50,80,130)
IN void theta6(vd d,vd*Z,vd*R){const double c=4*M_PI*M_PI;for(int b=0;b<6;b++)Z[b]=R[b]=V(0);for(int m=-1;m<=1;m++){vd r=d+(double)m,a=vexp(r*r*(-.05*c)),a2=a*a,a4=a2*a2,a8=a4*a4,a16=a8*a8,a32=a16*a16,e[6];
  e[0]=a8*a4*a;e[1]=a16*a4;e[2]=a32;e[3]=a32*a16*a2;e[4]=e[1]*e[1];e[4]=e[4]*e[4];e[5]=e[4]*e[3];for(int b=0;b<6;b++){Z[b]+=e[b];R[b]+=e[b]*r;}}}
IN void theta6(const H&d,H*Z,H*R){for(int b=0;b<6;b++)theta(d,4*M_PI*M_PI*BE[b],Z[b],R[b]);}
struct Six{const double*m;template<class S> void operator()(const S (*z)[2],S (*o)[2])const{for(int i=0;i<N;i++)zero(o[i][0]),zero(o[i][1]);const double*M=m;
  pairs<2>(z,true,[M](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> Q;Q Zx[6],Rx[6],Zy[6],Ry[6];theta6(X,Zx,Rx);theta6(Y,Zy,Ry);cst2(u[0]);cst2(u[1]);for(int b=0;b<6;b++){u[0]=u[0]+Rx[b]*Zy[b]*(-M_PI/156*M[b]);u[1]=u[1]+Zx[b]*Ry[b]*(-M_PI/156*M[b]);}},
    [&](int i,int j,S*u){for(int a=0;a<2;a++){axpy(o[i][a],1,u[a]);axpy(o[j][a],-1,u[a]);}});}
  static void cst2(vd&a){a=V(0);} static void cst2(H&a){cst(a,0);}};
struct One{template<class S> void operator()(const S (*z)[2],S (*o)[2])const{for(int i=0;i<N;i++)zero(o[i][0]),zero(o[i][1]);
  pairs<2>(z,true,[](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> Q;Q Zx,Rx,Zy,Ry;theta(X,8*M_PI*M_PI,Zx,Rx);theta(Y,8*M_PI*M_PI,Zy,Ry);u[0]=Rx*Zy*(-1.5*M_PI/156);u[1]=Zx*Ry*(-1.5*M_PI/156);},
    [&](int i,int j,S*u){for(int a=0;a<2;a++){axpy(o[i][a],1,u[a]);axpy(o[j][a],-1,u[a]);}});}};
// cos and sin of 2 pi m x, m = 0..6, and of an integer mode q
template<class S> struct Wv{S c[N][2][7],s[N][2][7];void set(const S (*z)[2]){for(int i=0;i<N;i++)for(int a=0;a<2;a++){cst0(c[i][a][0],1);zero(s[i][a][0]);S e=z[i][a]*(2*M_PI);c[i][a][1]=Cos(e);s[i][a][1]=Sin(e);for(int m=2;m<7;m++){c[i][a][m]=c[i][a][m-1]*c[i][a][1]-s[i][a][m-1]*s[i][a][1];s[i][a][m]=s[i][a][m-1]*c[i][a][1]+c[i][a][m-1]*s[i][a][1];}}}
  IN void get(const Wv&w,int i,const double*q,S&C,S&Z){int m=abs((int)q[0]),n=abs((int)q[1]);double e=q[0]<0?-1:1,f=q[1]<0?-1:1;zero(C);zero(Z);const S&a=w.c[i][0][m],&b=w.s[i][0][m],&c=w.c[i][1][n],&d=w.s[i][1][n];addmul(C,1,a,c);addmul(C,-e*f,b,d);addmul(Z,e,b,c);addmul(Z,f,a,d);}};
struct Triad{template<class S> void operator()(const S (*z)[2],S (*o)[2])const{const Par&p=par;static thread_local Wv<S> W;static thread_local S C[N][64],Z[N][64],c[64],s[64],r[64],t[64];W.set(z);const double f=1/sqrt(26.);
  for(int q=0;q<p.nq;q++){zero(c[q]);zero(s[q]);zero(r[q]);zero(t[q]);for(int i=0;i<N;i++){Wv<S>::get(W,i,p.fq[q],C[i][q],Z[i][q]);axpy(c[q],f,C[i][q]);axpy(s[q],f,Z[i][q]);}}
  for(int e=0;e<p.nabc;e++)for(int y=0;y<3;y++){int i=p.abc[y][e],h=p.abc[(y+1)%3][e],l=p.abc[(y+2)%3][e];double w=p.fw[e];addmul(r[i],w,c[h],c[l]);addmul(r[i],-w,s[h],s[l]);addmul(t[i],w,c[h],s[l]);addmul(t[i],w,s[h],c[l]);}
  for(int i=0;i<N;i++){zero(o[i][0]);zero(o[i][1]);for(int q=0;q<p.nq;q++){S u;zero(u);addmul(u,-f,Z[i][q],r[q]);addmul(u,-f,C[i][q],t[q]);for(int a=0;a<2;a++)if(p.fq[q][a]!=0)axpy(o[i][a],2*M_PI*p.fq[q][a],u);}}}};
struct Spin{template<class S> void operator()(const S (*z)[2],S (*o)[2])const{const Par&p=par;static thread_local Wv<S> W;static thread_local S C[N],Z[N];W.set(z);for(int i=0;i<N;i++){zero(o[i][0]);zero(o[i][1]);}
  for(int q=0;q<p.ng;q++){S c,s;zero(c);zero(s);for(int i=0;i<N;i++){double e=i<13?1:-1;Wv<S>::get(W,i,p.g[q],C[i],Z[i]);axpy(c,e/26,C[i]);axpy(s,e/26,Z[i]);}
    for(int i=0;i<N;i++){double e=i<13?1:-1;S u;zero(u);addmul(u,e,Z[i],c);addmul(u,-e,C[i],s);for(int a=0;a<2;a++)axpy(o[i][a],p.pv[q][a],u);}}}};
struct Sec{static constexpr int MX=8;AL double dx[MX][NA],dr[MX][NA],G[MX][MX];int n=0,at=0;
  void add(const double*x,const double*r,const double*px,const double*pr){double*a=dx[at],*b=dr[at];for(int j=0;j<NA;j++){a[j]=x[j]-px[j];b[j]=r[j]-pr[j];}n=std::min(n+1,MX);for(int i=0;i<n;i++){double t=0;for(int j=0;j<NA;j++)t+=b[j]*dr[i][j];G[at][i]=G[i][at]=t;}at=(at+1)%MX;}
  void step(double*x,const double*r){double A[MX][MX],c[MX];for(int i=0;i<n;i++){double t=0;for(int j=0;j<NA;j++)t+=dr[i][j]*r[j];c[i]=t/sqrt(G[i][i]);for(int j=0;j<n;j++)A[i][j]=G[i][j]/sqrt(G[i][i]*G[j][j]);A[i][i]+=1e-10;}
    for(int k=0;k<n;k++)for(int i=k+1;i<n;i++){double f=A[i][k]/A[k][k];for(int j=k;j<n;j++)A[i][j]-=f*A[k][j];c[i]-=f*c[k];}for(int k=n-1;k>=0;k--){for(int j=k+1;j<n;j++)c[k]-=A[k][j]*c[j];c[k]/=A[k][k];}
    for(int j=0;j<NA;j++)x[j]+=r[j];for(int i=0;i<n;i++){double f=c[i]/sqrt(G[i][i]);for(int j=0;j<NA;j++)x[j]-=f*(dx[i][j]+dr[i][j]);}}};
struct Hist{Sec K;AL double h[6][NA];int n=0,at=0;void push(const double*o){memcpy(h[at],o,sizeof h[0]);at=(at+1)%6;n++;}
  void get(double*o){int m=std::min(n,6);memset(o,0,sizeof(double)*NA);double c=1;for(int k=0;k<m;k++){c*=double(m-k)/(k+1);const double*u=h[(at-1-k+12)%6];double f=k&1?-c:c;for(int j=0;j<NA;j++)o[j]+=f*u[j];}}};
static long NIT=0,NST=0;
// x + D(x) = y
template<class F> static void inv(const F&D_,const double (*y)[2],double (*x)[2],Hist&T){AL double o[NA],r[NA]={},px[NA],pr[NA],X[NA]={};const double*Y=y[0];T.get(o);for(int j=0;j<52;j++)X[j]=Y[j]-o[j];double ep=0;
  for(int it=0;it<200;it++){D_((const double(*)[2])X,(double(*)[2])o);double e=0;for(int j=0;j<52;j++){r[j]=Y[j]-o[j]-X[j];e=std::max(e,fabs(r[j]));}NIT++;if(it&&e>1e-13)T.K.add(X,r,px,pr);memcpy(px,X,sizeof px);memcpy(pr,r,sizeof pr);
    if(T.K.n)T.K.step(X,r);else for(int j=0;j<52;j++)X[j]+=r[j];if(e<1e-12)break;if(it){double q=e/ep;if(q<.1&&e*q<1e-14)break;}ep=e;}
  NST++;memset(o,0,sizeof o);for(int j=0;j<52;j++){o[j]=Y[j]-X[j];x[j/2][j&1]=X[j];}T.push(o);}
template<class F> static void inv(const F&D_,const J (*y)[2],J (*x)[2],Hist&T){double vy[N][2],vx[N][2];for(int i=0;i<N;i++)for(int a=0;a<2;a++)vy[i][a]=y[i][a].v;inv(D_,vy,vx,T);static thread_local J s[N][2],o[N][2];static thread_local AL double A[52][56];
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){zero(s[i][a]);s[i][a].v=vx[i][a];s[i][a].g[a*NP+i]=1;}D_(s,o);
  for(int i=0;i<52;i++)for(int j=0;j<52;j++)A[i][j]=(i==j)+o[i/2][i&1].g[(j&1)*NP+j/2];
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){s[i][a]=y[i][a];s[i][a].v=vx[i][a];s[i][a].l=0;}J*R=s[0];
  for(int k=0;k<52;k++){double id=1/A[k][k];for(int r=k+1;r<52;r++){double f=A[r][k]*=id;for(int q=k+1;q<52;q++)A[r][q]-=f*A[k][q];LP R[r].g[q]-=f*R[k].g[q];}}
  for(int k=51;k>=0;k--){for(int r=k+1;r<52;r++){double f=A[k][r];LP R[k].g[q]-=f*R[r].g[q];}double id=1/A[k][k];LP R[k].g[q]*=id;}
  D_(s,o);double b[52];for(int i=0;i<52;i++)b[i]=y[i/2][i&1].l-o[i/2][i&1].l;for(int k=0;k<52;k++)for(int r=k+1;r<52;r++)b[r]-=A[r][k]*b[k];for(int k=51;k>=0;k--){for(int r=k+1;r<52;r++)b[k]-=A[k][r]*b[r];b[k]/=A[k][k];}
  for(int i=0;i<52;i++){x[i/2][i&1]=s[i/2][i&1];x[i/2][i&1].l=b[i];}}
template<class S> static void triads(const Tri&T,const S (*z)[2],S&out){static thread_local Wv<S> W;static thread_local S re[201],im[201];W.set(z);const double f=1/sqrt(26.);
  for(int q=0;q<T.nm;q++){zero(re[q]);zero(im[q]);for(int i=0;i<N;i++){S C,Z;Wv<S>::get(W,i,T.q[q],C,Z);axpy(re[q],f*T.sg[q][i],C);axpy(im[q],f*T.sg[q][i],Z);}}cst0(re[T.nm],1);zero(im[T.nm]);
  for(int e=0;e<T.nt;e++){int a=T.ix[0][e],b=T.ix[1][e],c=T.ix[2][e];S r,i;zero(r);zero(i);addmul(r,1,re[a],re[b]);addmul(r,-1,im[a],im[b]);addmul(i,1,re[a],im[b]);addmul(i,1,im[a],re[b]);addmul(out,T.w[e],r,re[c]);addmul(out,-T.w[e],i,im[c]);}}
template<class S> static void copy(S (*a)[2],const S (*b)[2]){for(int i=0;i<N;i++)for(int k=0;k<2;k++)a[i][k]=b[i][k];}
template<class Q> static void ewald(const Q&X,const Q&Y,Q*u){Q s=Six0(X);for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++){Q x=X+(double)a,y=Y+(double)b,r=Sqrt(x*x+y*y),i=Inv(r);s=s+Erfc(r*3.5)*i;if(!a&&!b)s=s+Erfc(r*par.al)*i*(-1.);}u[0]=s;}
template<class S> static void core(const S (*x)[2],S&out,double&sign){const Par&p=par;static thread_local S F[N][2],y[N][2],q[N][12],v[N][6][2],h[N][9];
  for(int i=0;i<N;i++){for(int a=0;a<2;a++)zero(F[i][a]);for(auto&z:q[i])zero(z);for(auto&z:v[i])zero(z[0]),zero(z[1]);}
  static const double cen[6]={.18,.55,1.05,1.8,3.,5.},wid[6]={.23,.34,.50,.75,1.1,1.6},bet[3]={.35,1.,2.8};
  pairs<16>(x,true,[&p](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> Q;Q t=Sqrt(X*X+Y*Y)*2.;__mmask8 in=lt(val(t),V(1));Q z=Six0(X),m=t+(-1.),c=sel(in,m*m*m,z);auto po=[&](const double*a,int n){Q r=t*a[n-1]+a[n-2];for(int l=n-3;l>=0;l--)r=r*t+a[l];return c*r;};
    u[0]=po(p.uc[0],9);u[1]=po(p.uc[1],9);Q e0=po(p.ec[0],8),e1=po(p.ec[1],8);u[2]=e0*X;u[3]=e0*Y;u[4]=e1*X;u[5]=e1*Y;
    Q sx=Sin(X*M_PI),sy=Sin(Y*M_PI),s=(sx*sx+sy*sy)*(26/(M_PI*M_PI));for(int k=0;k<6;k++){Q g=(s+(-cen[k]))*(1/wid[k]);u[6+k]=Exp(g*g*(-.5))*.5;}
    for(int k=0;k<3;k++)u[12+k]=Exp(s*(-bet[k]));u[15]=z;},
    [&](int i,int j,S*u){int d=(i<13)!=(j<13);axpy(out,1,u[d]);for(int a=0;a<2;a++){axpy(F[i][a],1,u[2+2*d+a]);axpy(F[j][a],-1,u[2+2*d+a]);}for(int k=0;k<6;k++){axpy(q[i][6*d+k],1,u[6+k]);axpy(q[j][6*d+k],1,u[6+k]);}
      S w[2];for(int a=0;a<2;a++)w[a]=Sin((x[i][a]-x[j][a])*(2*M_PI))*(1/(2*M_PI));for(int k=0;k<3;k++)for(int a=0;a<2;a++){S m=u[12+k]*w[a];axpy(v[i][3*d+k][a],1,m);axpy(v[j][3*d+k][a],-1,m);}});
  static thread_local Wv<S> W;W.set(x);for(int g=0;g<p.ng;g++){S A[2],B[2];for(int e=0;e<2;e++){zero(A[e]);zero(B[e]);}for(int i=0;i<N;i++){S C,Z;Wv<S>::get(W,i,p.g[g],C,Z);A[i>=13]+=C;B[i>=13]+=Z;}
    S a=A[0]+A[1],b=B[0]+B[1],c=A[0]-A[1],d=B[0]-B[1];addmul(out,p.pr[g],a,a);addmul(out,p.pr[g],b,b);addmul(out,p.ps[g],c,c);addmul(out,p.ps[g],d,d);out=out+(-26*(p.pr[g]+p.ps[g]));}
  for(int i=0;i<N;i++){for(int a=0;a<2;a++){addmul(out,.5*p.p16,F[i][a],F[i][a]);y[i][a]=x[i][a]+F[i][a];}
    for(int k=0;k<64;k++){S t;cst0(t,p.bb[k]);for(int e=0;e<12;e++)axpy(t,p.w[e][k],q[i][e]);axpy(out,p.a[k],Tanh(t));}
    cst0(h[i][0],1);for(int k=0;k<8;k++){S t;cst0(t,p.bias[k]);for(int e=0;e<12;e++)axpy(t,p.proj[e][k],q[i][e]);h[i][1+k]=Tanh(t);}
    for(int c=0;c<6;c++){S t;zero(t);for(int k=0;k<9;k++)axpy(t,p.bc[c][k],h[i][k]);for(int a=0;a<2;a++)addmul(y[i][a],1,v[i][c][a],t);for(int d=c;d<6;d++)for(int a=0;a<2;a++)addmul(out,26*p.theta[c][d],v[i][c][a],v[i][d][a]);}}
  pwdet<16>(&p.kv[0][0],6,0,13,y,out,sign);pwdet<16>(&p.kv[0][0],6,13,13,y,out,sign);}
template<class S> static void sq(S&out,double c,const S (*y)[2],const S (*x)[2]){for(int i=0;i<N;i++)for(int a=0;a<2;a++){S d=y[i][a]-x[i][a];addmul(out,c,d,d);}}
template<class Q,class S> void eval(const double*X,S&out,double&sign){const Par&p=par;constexpr bool jet=!std::is_same_v<S,double>;static thread_local S y[N][2],x[N][2],s0;zero(s0);sign=1;
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){zero(y[i][a]);if constexpr(jet){y[i][a].v=X[2*i+a]/p.L;y[i][a].g[a*NP+i]=1;}else y[i][a]=X[2*i+a]/p.L;}
  auto flow=[&](const auto&F,int n,auto after){Hist T;for(int s=0;s<n;s++){inv(F,(const S(*)[2])y,x,T);after(n-1-s);copy(y,(const S(*)[2])x);}};auto none=[](int){};
  flow(Six{p.M4},8,[&](int s){if(s)return;sq(s0,-8/5.*p.len*p.len/(2*p.time)*25,(const S(*)[2])y,(const S(*)[2])x);
    double c=-8/5.*p.time/p.len;pairs<1>((const S(*)[2])x,true,[](auto&X,auto&Y,auto*u){ewald(X,Y,u);},[&](int,int,S*u){axpy(s0,c,u[0]);});
    static thread_local Wv<S> W;W.set(x);for(int q=0;q<p.nl;q++){S A,B;zero(A);zero(B);for(int i=0;i<N;i++){S C,Z;Wv<S>::get(W,i,p.lq[q],C,Z);A+=C;B+=Z;}addmul(s0,c*p.lw[q],A,A);addmul(s0,c*p.lw[q],B,B);s0=s0+(-26*c*p.lw[q]);}});
  flow(Six{p.M3},3,[&](int s){if(s)return;sq(s0,4096*p.sq3*9,(const S(*)[2])y,(const S(*)[2])x);
    pairs<1>((const S(*)[2])x,true,[](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> R_;R_ Zx[6],Rx[6],Zy[6],Ry[6];theta6(X,Zx,Rx);theta6(Y,Zy,Ry);u[0]=Six0(X);for(int b=0;b<6;b++)u[0]=u[0]+Zx[b]*Zy[b]*par.P3[b];},[&](int,int,S*u){axpy(s0,4*M_PI/26,u[0]);});
    double c=0;for(int b=0;b<6;b++){double z=0;for(int m=-1;m<=1;m++)z+=exp(-4*M_PI*M_PI*BE[b]*m*m);c+=p.P3[b]*(2*M_PI*z*z-2*M_PI);}s0=s0+c;});
  flow(One{},8,[&](int s){double w=-2*(s?p.C1/7:p.C0),u2=-2*(s?p.A1/7:p.A0);pairs<1>((const S(*)[2])x,true,[w,u2](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> R_;R_ Zx,Rx,Zy,Ry;theta(X,4*M_PI*M_PI,Zx,Rx);theta(Y,4*M_PI*M_PI,Zy,Ry);u[0]=Zx*Zy*w;theta(X,8*M_PI*M_PI,Zx,Rx);theta(Y,8*M_PI*M_PI,Zy,Ry);u[0]=u[0]+Zx*Zy*u2;},
      [&](int,int,S*u){axpy(s0,4*M_PI/26,u[0]);});for(int k=0;k<2;k++){double z=1+2*exp(-4*M_PI*M_PI*(k+1));s0=s0+(k?u2:w)*(2*M_PI*z*z-13);}});
  flow(Triad{},18,none);triads(p.t1,(const S(*)[2])y,s0);flow(Spin{},1,none);triads(p.t0,(const S(*)[2])y,s0);core((const S(*)[2])y,s0,sign);
  out=s0;if constexpr(jet){double i=1/p.L;out.l*=i*i;LP out.g[q]*=i;}}
static void kvinit(){int e=0;for(int i=0;i<26;i++)for(int j=i+1;j<26;j++){PI_[e]=i;PJ_[e++]=j;}for(;e<328;e++){PI_[e]=24;PJ_[e]=25;}}
#include "drive.hpp"
extern "C" double iters(){return NST?(double)NIT/NST:0;}
