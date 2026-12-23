// 26 electrons at rs 30 (upstream #42): four explicit Euler steps of a Gaussian pair field, a Slater-Jastrow-backflow core with small
// node and edge networks, five pairing determinants and two pairs of Pfaffians. Plain transcription for a scalar type S.
#define DIM 2
#include <type_traits>
#include "hv.hpp"
struct Par{double L,rs,Lc,off;double sp[2][6];double u[2][9],eta[2][8];double tw[3][5],pp[3][5],aa[3][5],pa[3][5];double xw[3][5],bs[3][5],q4[3][5],s2[3][9];
  double Wn[8][8],bn[8],We[6][8],be[8],ebf[8],nbs[8],nbo[8],nJ[8],eJ[8];int ng;double g[64][2],gp[64],gs[64],gc[64][2],gz[64][2];
  int nb,nt;double bq[32][2];int tr[3][400];double tc[400];double she[4][8];int nk;double kq[64][2];int ks[64];double bcs[6],g1,gx[3],pg[8],psh[8];
  double sw[4],s4[5],s5[3],bf[2],en[8],ee[8],pw[2],pa2[2];} par;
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
IN H Cos(const H&a){vd s=vsin(a.v),c=vcos(a.v);return fun(a,c,-s,-c);}
typedef std::pair<int,int> II;constexpr int PK=328/8,NPR=325,NA=56;static int PI_[328],PJ_[328];static const double BE[6]={.65,1.,1.6,2.5,4.,6.5};
IN double Log(double a){return log(fabs(a));} IN J Log(const J&a){double i=1/a.v;return fun(a,log(fabs(a.v)),i,-i*i);} IN void cst0(double&a,double v){a=v;} IN void cst0(J&a,double v){zero(a);a.v=v;}
IN vd V8(double a){return V(a);}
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
// cos and sin of 2 pi m x, m = 0..6, and of an integer mode q
template<class S> struct Wv{S c[N][2][7],s[N][2][7];void set(const S (*z)[2]){for(int i=0;i<N;i++)for(int a=0;a<2;a++){cst0(c[i][a][0],1);zero(s[i][a][0]);S e=z[i][a]*(2*M_PI);c[i][a][1]=Cos(e);s[i][a][1]=Sin(e);for(int m=2;m<7;m++){c[i][a][m]=c[i][a][m-1]*c[i][a][1]-s[i][a][m-1]*s[i][a][1];s[i][a][m]=s[i][a][m-1]*c[i][a][1]+c[i][a][m-1]*s[i][a][1];}}}
  IN void get(const Wv&w,int i,const double*q,S&C,S&Z){int m=abs((int)q[0]),n=abs((int)q[1]);double e=q[0]<0?-1:1,f=q[1]<0?-1:1;zero(C);zero(Z);const S&a=w.c[i][0][m],&b=w.s[i][0][m],&c=w.c[i][1][n],&d=w.s[i][1][n];addmul(C,1,a,c);addmul(C,-e*f,b,d);addmul(Z,e,b,c);addmul(Z,f,a,d);}};

static const double MSM[5]={1,2,3,4,6};
template<class S> static double ldet(S (*M)[13],int n,S&la){double sg=1;int pv[13];for(int i=0;i<n;i++)pv[i]=i;zero(la);for(int c=0;c<n;c++){int b=c;for(int i=c+1;i<n;i++)if(fabs(val(M[pv[i]][c]))>fabs(val(M[pv[b]][c])))b=i;if(b!=c){std::swap(pv[b],pv[c]);sg=-sg;}S*R=M[pv[c]];if(val(R[c])<0)sg=-sg;la+=Log(R[c]);
    S iv=Inv(R[c]);for(int i=c+1;i<n;i++){S*T=M[pv[i]];S f=T[c]*iv;for(int j=c+1;j<n;j++)addmul(T[j],-1,f,R[j]);}}return sg;}
// Pfaffian by skew elimination with pivoting: sign and log
template<class S> static double lpf(S (*M)[26],S&la){double sg=1;zero(la);for(int i=0;i<25;i+=2){int b=i+1;for(int k=i+2;k<26;k++)if(fabs(val(M[i][k]))>fabs(val(M[i][b])))b=k;
    if(b!=i+1){for(int k=0;k<26;k++)std::swap(M[i+1][k],M[b][k]);for(int k=0;k<26;k++)std::swap(M[k][i+1],M[k][b]);sg=-sg;}
    if(val(M[i][i+1])<0)sg=-sg;la+=Log(M[i][i+1]);S iv=Inv(M[i][i+1]);static thread_local S u[26];for(int k=i+2;k<26;k++)u[k]=M[i][k]*iv;
    for(int k=i+2;k<26;k++)for(int l=k+1;l<26;l++){addmul(M[k][l],1,M[i+1][k],u[l]);addmul(M[k][l],-1,u[k],M[i+1][l]);M[l][k]=M[k][l]*(-1.);}}return sg;}
template<class S> static void radial(const S (*x)[2],double sc,S&out){pairs<2>(x,true,[](auto&X,auto&Y,auto*u){auto a=Sin(X*M_PI),b=Sin(Y*M_PI);auto d2=(a*a+b*b)*(par.L*par.L/(M_PI*M_PI));auto f=Sqrt(d2)*Exp(d2*(-16/(par.rs*par.rs)));u[0]=f*(1/3.);u[1]=f;},[&](int i,int j,S*u){axpy(out,sc,u[(i<13)!=(j<13)]);});}
template<class S> static S sq1(const S&a,const S&b,double c){S t;cst0(t,c);addmul(t,1,a,a);addmul(t,1,b,b);return t;}
template<class Q,class S> void eval(const double*X0,S&out,double&sign){const Par&p=par;constexpr bool jet=!std::is_same_v<S,double>;constexpr int U=13;static thread_local S x[N][2],o[N][2],s0;zero(s0);const double L=p.L,rs=p.rs,k0=2*M_PI/L;
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){zero(x[i][a]);if constexpr(jet){x[i][a].v=X0[2*i+a]/L;x[i][a].g[a*NP+i]=1/L;}else x[i][a]=X0[2*i+a]/L;}
  const S (*cx)[2]=(const S(*)[2])x;radial(cx,1.,s0);
  for(int st=0;st<4;st++){for(int i=0;i<N;i++)zero(o[i][0]),zero(o[i][1]);
    pairs<4>(cx,true,[](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> R;R Zx[6],Rx[6],Zy[6],Ry[6];theta6(X,Zx,Rx);theta6(Y,Zy,Ry);for(int k=0;k<4;k++)u[k]=Six0(X);for(int b=0;b<6;b++){R f=Rx[b]*Zy[b],g=Zx[b]*Ry[b];for(int s=0;s<2;s++){double w=-M_PI/156*par.sp[s][b]*.25;u[2*s]=u[2*s]+f*w;u[2*s+1]=u[2*s+1]+g*w;}}},
      [&](int i,int j,S*u){int s=(i<U)!=(j<U);for(int a=0;a<2;a++){axpy(o[i][a],1,u[2*s+a]);axpy(o[j][a],-1,u[2*s+a]);}});
    for(int i=0;i<N;i++)for(int a=0;a<2;a++)x[i][a]+=o[i][a];}
  radial(cx,-1.,s0);
  static thread_local S y[N][2],Z[2][N][3][5][2],pg[325][5],rho[N][2][3],V[N][2][2],rt[N];static thread_local int ne;ne=0;
  for(int i=0;i<N;i++){for(int a=0;a<2;a++){y[i][a]=x[i][a]*L;for(int h=0;h<2;h++)zero(V[i][h][a]);}for(int h=0;h<2;h++)for(int w=0;w<3;w++){zero(rho[i][h][w]);for(int m=0;m<5;m++)zero(Z[h][i][w][m][0]),zero(Z[h][i][w][m][1]);}}
  pairs<43>(cx,true,[&p,L,rs,k0](auto&X,auto&Y,auto*u){typedef std::decay_t<decltype(X)> R;R dx=X*L,dy=Y*L,r2=dx*dx+dy*dy,r=Sqrt(r2),z=Six0(X);__mmask8 in=lt(val(r),V8(p.Lc));R t=r+(-p.Lc),c=sel(in,t*t*t,z);
      auto po=[&](const double*a,int n){R q=r*a[n-1]+a[n-2];for(int l=n-3;l>=0;l--)q=q*r+a[l];return c*q;};u[0]=po(p.u[0],9);u[1]=po(p.u[1],9);R e=po(p.eta[0],8);u[2]=e*dx;u[3]=e*dy;e=po(p.eta[1],8);u[4]=e*dx;u[5]=e*dy;
      R ax=X*(2*M_PI),ay=Y*(2*M_PI),va=Cos(ax)*(-1.)+1.,vb=Cos(ay)*(-1.)+1.;double ks=k0*rs;R va2=va*va,vb2=vb*vb,tt=(va+vb+(va2+vb2)*(1/6.)+(va2*va+vb2*vb)*(2/45.))*(1/(ks*ks));static const double W[3]={.7,1.3,2.2};for(int w=0;w<3;w++)u[6+w]=Exp(tt*(-1/(W[w]*W[w])));
      u[9]=Sin(ax)*(1/ks)*(va*(1/3.)+va2*(2/15.)+1.);u[10]=Sin(ay)*(1/ks)*(vb*(1/3.)+vb2*(2/15.)+1.);
      R q=r2*(-1/(p.Lc*p.Lc))+1.,cut=sel(in,q*q*q,z);static const double WS[3]={1.2,2.,3.};R g[3],d0=z,d1=z;
      for(int w=0;w<3;w++){double iw=1/(WS[w]*rs);g[w]=Exp(r2*(-.5*iw*iw))*cut;R a=dx*iw,b=dy*iw,re=a,im=b,rr=r2*(iw*iw),pr=rr,g2=g[w]*g[w];int m=0;for(int k=1;k<=6;k++){if(k>1){R n=re*a-im*b;im=re*b+im*a;re=n;pr=pr*rr;}if(k==5)continue;u[11+10*w+2*m]=g[w]*re;u[12+10*w+2*m]=g[w]*im;R h=g2*pr;d0=d0+h*(-2*(p.tw[w][m]+p.pp[w][m]));d1=d1+h*(-2*(p.tw[w][m]+p.aa[w][m]));m++;}}
      static const int I[3]={0,0,1},K[3]={1,2,2};for(int e=0;e<3;e++){R h=g[I[e]]*g[K[e]],rr=r2*(1/(WS[I[e]]*WS[K[e]]*rs*rs)),pr=rr;int m=0;for(int k=1;k<=6;k++){if(k>1)pr=pr*rr;if(k==5)continue;R f=h*pr*(-2*p.xw[e][m]);d0=d0+f;d1=d1+f;m++;}}u[41]=d0;u[42]=d1;},
    [&](int i,int j,S*u){int h=(i<U)!=(j<U);axpy(s0,1,u[h]);axpy(s0,1,u[41+h]);for(int a=0;a<2;a++){axpy(y[i][a],1,u[2+2*h+a]);axpy(y[j][a],-1,u[2+2*h+a]);}
      for(int w=0;w<3;w++){axpy(rho[i][h][w],1,u[6+w]);axpy(rho[j][h][w],1,u[6+w]);for(int m=0;m<5;m++)for(int c=0;c<2;c++){axpy(Z[h][i][w][m][c],1,u[11+10*w+2*m+c]);axpy(Z[h][j][w][m][c],((int)MSM[m]&1)?-1:1,u[11+10*w+2*m+c]);}}
      for(int a=0;a<2;a++){S t=u[7]*u[9+a];axpy(V[i][h][a],1,t);axpy(V[j][h][a],-1,t);}for(int k=0;k<5;k++)pg[ne][k]=u[6+k];ne++;});
  // three-body and four-body terms
  for(int i=0;i<N;i++){static thread_local S T[3][5][2],E[3][5][2];for(int w=0;w<3;w++)for(int m=0;m<5;m++){S*A=Z[0][i][w][m],*B=Z[1][i][w][m],*t=T[w][m];for(int c=0;c<2;c++){t[c]=A[c]+B[c];addmul(s0,p.tw[w][m],t[c],t[c]);addmul(s0,p.pp[w][m],A[c],A[c]);addmul(s0,p.aa[w][m],B[c],B[c]);addmul(s0,p.pa[w][m],A[c],B[c]);}
      S f=Inv(Sqrt(sq1(t[0],t[1],p.s2[w][m])));E[w][m][0]=t[0]*f;E[w][m][1]=t[1]*f;S a2=sq1(E[w][m][0],E[w][m][1],0.);addmul(s0,p.q4[w][m],a2,a2);}
    static const int I[3]={0,0,1},K[3]={1,2,2},A1[5]={0,0,1,1,2},A2[5]={0,1,1,3,2},A3[5]={1,2,3,4,4};for(int e=0;e<3;e++)for(int m=0;m<5;m++)for(int c=0;c<2;c++)addmul(s0,p.xw[e][m],T[I[e]][m][c],T[K[e]][m][c]);
    for(int w=0;w<3;w++)for(int b=0;b<5;b++){S*a=E[w][A1[b]],*d=E[w][A2[b]],*f=E[w][A3[b]];S r,q;zero(r);zero(q);addmul(r,1,a[0],d[0]);addmul(r,-1,a[1],d[1]);addmul(q,1,a[0],d[1]);addmul(q,1,a[1],d[0]);addmul(s0,p.bs[w][b],r,f[0]);addmul(s0,p.bs[w][b],q,f[1]);}}
  // node network
  static thread_local S z[N][8],me[325][8],gn[N][2],mean[2];static const double MU[8]={0.009832,0.095005,0.3452,0.014115,0.114711,0.367145,0.627912,0.634154},SD[8]={0.009765,0.02944,0.036894,0.010579,0.028006,0.034306,0.308476,0.313184},EM[6]={0.012059,0.105252,0.356611,-0.04,0.210504,0.021711},ES[6]={0.043705,0.155708,0.207616,0.9992,0.014282,1.269835};
  zero(mean[0]);zero(mean[1]);for(int i=0;i<N;i++){S h[8];for(int w=0;w<3;w++){h[w]=rho[i][0][w]*(1/12.);h[3+w]=rho[i][1][w]*(1/13.);}for(int s=0;s<2;s++)h[6+s]=Sqrt(sq1(V[i][s][0],V[i][s][1],1e-4));rt[i]=(rho[i][0][1]+rho[i][1][1])*(1/25.);for(int k=0;k<8;k++)h[k]=(h[k]+(-MU[k]))*(1/SD[k]);
    S a,b;zero(a);zero(b);for(int k=0;k<8;k++){S t;cst0(t,p.bn[k]);for(int e=0;e<8;e++)axpy(t,p.Wn[e][k],h[e]);z[i][k]=Tanh(t);axpy(s0,p.nJ[k],z[i][k]);axpy(a,p.nbs[k],z[i][k]);axpy(b,p.nbo[k],z[i][k]);}
    for(int c=0;c<2;c++){zero(gn[i][c]);addmul(gn[i][c],rs,a,V[i][0][c]);addmul(gn[i][c],rs,b,V[i][1][c]);axpy(mean[c],1/26.,gn[i][c]);}}
  for(int e=0;e<325;e++){int i=PI_[e],j=PJ_[e];S h[6];for(int w=0;w<3;w++)h[w]=pg[e][w];cst0(h[3],(i<U)==(j<U)?1.:-1.);h[4]=rt[i]+rt[j];zero(h[5]);for(int c=0;c<2;c++){S d=V[i][0][c]+V[i][1][c]-V[j][0][c]-V[j][1][c];addmul(h[5],1,d,pg[e][3+c]);}for(int k=0;k<6;k++)h[k]=(h[k]+(-EM[k]))*(1/ES[k]);
    S w;zero(w);for(int k=0;k<8;k++){S t;cst0(t,p.be[k]);for(int q=0;q<6;q++)axpy(t,p.We[q][k],h[q]);me[e][k]=pg[e][2]*Tanh(t);axpy(s0,p.eJ[k],me[e][k]);axpy(w,p.ebf[k],me[e][k]);}for(int c=0;c<2;c++){S t=w*pg[e][3+c];axpy(y[i][c],rs,t);axpy(y[j][c],-rs,t);}}
  static thread_local Wv<S> W;W.set(cx);for(int g=0;g<p.ng;g++){static thread_local S C[N],D_[N];S A[2],B[2];for(int h=0;h<2;h++){zero(A[h]);zero(B[h]);}for(int i=0;i<N;i++){Wv<S>::get(W,i,p.g[g],C[i],D_[i]);A[i>=U]+=C[i];B[i>=U]+=D_[i];}
    S a=A[0]+A[1],b=B[0]+B[1],c=A[0]-A[1],d=B[0]-B[1];addmul(s0,p.gp[g],a,a);addmul(s0,p.gp[g],b,b);s0=s0+(-26*p.gp[g]);addmul(s0,p.gs[g],c,c);addmul(s0,p.gs[g],d,d);
    for(int i=0;i<N;i++){double e=i<U?1:-1;S t,q;zero(t);zero(q);addmul(t,1,D_[i],a);addmul(t,-1,C[i],b);addmul(q,e,D_[i],c);addmul(q,-e,C[i],d);for(int k=0;k<2;k++){axpy(y[i][k],p.gc[g][k],t);axpy(y[i][k],p.gz[g][k],q);}}}
  {static thread_local S C[32],D_[32];for(int g=0;g<p.nb;g++){zero(C[g]);zero(D_[g]);for(int i=0;i<N;i++){S a,b;Wv<S>::get(W,i,p.bq[g],a,b);C[g]+=a;D_[g]+=b;}}
   for(int e=0;e<p.nt;e++){int a=p.tr[0][e],b=p.tr[1][e],c=p.tr[2][e];S r,q;zero(r);zero(q);addmul(r,1,C[a],C[b]);addmul(r,-1,D_[a],D_[b]);addmul(q,1,C[a],D_[b]);addmul(q,1,D_[a],C[b]);addmul(s0,p.tc[e],r,C[c]);addmul(s0,-p.tc[e],q,D_[c]);}}
  for(int i=0;i<N;i++)for(int c=0;c<2;c++){y[i][c]+=gn[i][c];axpy(y[i][c],-1,mean[c]);}
  // pairing matrices
  static thread_local S G0[U][U],G1[5][U][U],Tm[U][U],k1[U][U],cs[N][64],sn[N][64],ya[N][2],yb[N][2],esh[N][4],en[N];auto phases=[&](const S (*Y)[2],int nk){for(int i=0;i<N;i++)for(int q=0;q<nk;q++){S t=Y[i][0]*(k0*p.kq[q][0])+Y[i][1]*(k0*p.kq[q][1]);cs[i][q]=Cos(t);sn[i][q]=Sin(t);}};
  auto r2p=[&](const S&a,const S&b){S u=Sin(a*(M_PI/L)),v=Sin(b*(M_PI/L));return sq1(u,v,0.)*(L*L/(M_PI*M_PI));};
  phases((const S(*)[2])y,p.nk);for(int i=0;i<N;i++){for(int s=0;s<4;s++){cst0(esh[i][s],1);for(int k=0;k<8;k++)axpy(esh[i][s],p.she[s][k],z[i][k]);}cst0(en[i],1);for(int k=0;k<8;k++)axpy(en[i],p.en[k],z[i][k]);}
  static thread_local int pid[26][26];static thread_local bool init=false;if(!init){for(int e=0;e<325;e++)pid[PI_[e]][PJ_[e]]=e;init=true;}
  for(int i=0;i<U;i++)for(int j=0;j<U;j++){S f[9];for(auto&t:f)zero(t);for(int q=0;q<p.nk;q++){addmul(f[p.ks[q]],2,cs[i][q],cs[U+j][q]);addmul(f[p.ks[q]],2,sn[i][q],sn[U+j][q]);}
    S&G=G0[i][j];G=esh[i][0]*esh[U+j][0];for(int s=0;s<3;s++){S t=esh[i][s+1]*esh[U+j][s+1];addmul(G,1,t,f[s]);}for(int s=0;s<6;s++)axpy(G,p.bcs[s],f[3+s]);S r2=r2p(y[i][0]-y[U+j][0],y[i][1]-y[U+j][1]);S&K=k1[i][j];K=Exp(r2*(-.5/(rs*rs)));axpy(G,p.g1,K);static const double EW[3]={.5,1.8,3.},W5[3]={.65,1.4,2.5};
    for(int w=0;w<3;w++)axpy(G,p.gx[w],Exp(r2*(-.5/(EW[w]*EW[w]*rs*rs))));const S*m=me[pid[i][U+j]];S a,b,c;zero(a);zero(b);zero(c);for(int k=0;k<8;k++){axpy(a,p.pg[k],m[k]);axpy(b,p.psh[k],m[k]);axpy(c,p.ee[k],m[k]);}addmul(G,1,a,K);G+=b;
    G1[0][i][j]=G;for(int s=0;s<5;s++)axpy(G1[0][i][j],p.s4[s],f[s]);G1[1][i][j]=G;for(int w=0;w<3;w++)axpy(G1[1][i][j],p.s5[w],Exp(r2*(-.5/(W5[w]*W5[w]*rs*rs))));G1[3][i][j]=G;S t=en[i]*en[U+j]+(-1.)+c;addmul(G1[3][i][j],1,t,K);}
  for(int i=0;i<N;i++)for(int c=0;c<2;c++){S r=x[i][c]*L;ya[i][c]=r+(y[i][c]-r)*(1+p.bf[0]);}int nf=0;while(nf<p.nk&&p.ks[nf]<3)nf++;phases((const S(*)[2])ya,nf);
  for(int i=0;i<U;i++)for(int j=0;j<U;j++){S&G=G1[2][i][j];cst0(G,1);for(int q=0;q<nf;q++){addmul(G,2,cs[i][q],cs[U+j][q]);addmul(G,2,sn[i][q],sn[U+j][q]);}axpy(G,p.g1+p.bf[1],Exp(r2p(ya[i][0]-ya[U+j][0],ya[i][1]-ya[U+j][1])*(-.5/(rs*rs))));}
  auto det=[&](const S (*G)[U],double l0,bool first,S&T)->double{for(int i=0;i<U;i++)for(int j=0;j<U;j++)Tm[i][j]=G[i][j];S la;double sg=ldet(Tm,U,la);if(first)l0=val(la);T=Exp(la+(-l0))*sg;return l0;};
  S d0,T,Sm;double l0=det((const S(*)[U])G0,0,true,d0);Sm=d0*(1-p.sw[1]-p.sw[3]-p.pw[0]-p.pw[1]);for(int c=0;c<4;c++){det((const S(*)[U])G1[c],l0,false,T);axpy(Sm,p.sw[c],T);}
  static thread_local S Fp[2][2][U][U],A[26][26];for(int w=0;w<2;w++){double wd=w?1.5:.8;for(int h=0;h<2;h++)for(int i=0;i<U;i++){zero(Fp[0][h][i][i]);zero(Fp[1][h][i][i]);for(int j=i+1;j<U;j++){S d[2]={y[U*h+i][0]-y[U*h+j][0],y[U*h+i][1]-y[U*h+j][1]};S g=Exp(r2p(d[0],d[1])*(-.5/(wd*wd*rs*rs)))*p.pa2[w];for(int c=0;c<2;c++){Fp[c][h][i][j]=Sin(d[c]*k0)*g;Fp[c][h][j][i]=Fp[c][h][i][j]*(-1.);}}}
    for(int c=0;c<2;c++){for(int i=0;i<U;i++)for(int j=0;j<U;j++){A[i][j]=Fp[c][0][i][j];A[U+i][U+j]=Fp[c][1][i][j];A[i][U+j]=G0[i][j];A[U+j][i]=G0[i][j]*(-1.);}S la;double sg=lpf(A,la);axpy(Sm,.5*p.pw[w]*sg,Exp(la+(-l0)));}}
  sign=val(Sm)<0?-1:1;out=s0+Log(Sm)+(l0-p.off);}
static void kvinit(){int e=0;for(int i=0;i<26;i++)for(int j=i+1;j<26;j++){PI_[e]=i;PJ_[e++]=j;}for(;e<328;e++){PI_[e]=24;PJ_[e]=25;}}
#include "drive.hpp"
