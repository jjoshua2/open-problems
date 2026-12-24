// 2D square-cell states with an outer flow: psi(y) = base(x) * pair and density factors, x = inverse of 8 Euler steps of a
// Gaussian pair flow (one or two layers). Works in box units. The Laplacian carries the dense Jacobian dx/dy.
#define DIM 2
#include <type_traits>
#include <cstdio>
#include <map>
#include <vector>
#include "hv.hpp"
#define NDN (N-NUP)
constexpr int MM=(NUP+7)/8*8,N2=2*N;
struct Par{
  double L,Lc,rs,rate; int layers; double h;
  double u[2][16],eta[2][16]; int nu,neta; double capw;
  int nk; double k[128][2];
  int nm; double m[2400][2],cm[2400]; int nms; double ms[64][2],cms[64];     // density modes (integer, half set): charge, spin
  int nW; double sW[12],cW[12];   // sum_j sW[j] erf(cW[j] d) / d, d in bohr
  int three; double S3[12][12]; //                                                     // sW*(erf(cW1 d)-erf(cW2 d))/d, d in bohr
  double gr[2],ar;                                                        // radial factor gamma d exp(-(ar d)^2)
  double pP,alpha,eta0; double kD;                                        // pP*(real-space Ewald) ; -kD*|D|^2
  double tcap;                                                            // limit of the three-electron exponent of each electron (0: none)
} par;
static double kvf[256];
static const double BETA[6]={.65,1.,1.6,2.5,4.,6.5},SP[6]={0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325};
struct AL Pos{double v[2][NP],l[2][NP];double g[2][NP][D];double W[2][2][NP][NP];};
// all widths are multiples of .05: 13,20,32,50,80,130 (powers of one exponential)
IN void gau(vd r2,double c,vd*e){vd a=vexp(r2*(-.05*c)),a2=a*a,a4=a2*a2,a8=a4*a4,a16=a8*a8,a32=a16*a16;e[0]=a8*a4*a;e[1]=a16*a4;e[2]=a32;e[3]=a32*a16*a2;e[4]=e[1]*e[1];e[4]=e[4]*e[4];e[5]=e[4]*e[3];}
// moments sum_m (d+m)^p exp(-c b (d+m)^2) over the two nearest images (|d|<=1/2; the next one is below exp(-4 pi^2 .65 rate)<2e-16 for N>=37, third image kept below that)
// the second image matters only for the widest factors: exp(-c b/4) is below 1e-14 from the third one on for N>=57, and below 1e-12 for all at N>=110
template<int np> IN void moms(vd d,double c,vd M[np][6]){__mmask8 pos=lt(V(0),d);constexpr int NI=N>=110?1:N>=37?2:3;for(int m=0;m<NI;m++){vd r=m==0?d:m==1?d-sel(pos,V(1),V(-1)):d+sel(pos,V(1),V(-1));
  if(m&&N>=57){vd a=vexp(r*r*(-.05*c)),a2=a*a,a4=a2*a2,a8=a4*a4,e[2]={a8*a4*a,a8*a8*a4};for(int b=0;b<2;b++){vd t=e[b];for(int p=0;p<np;p++){M[p][b]+=t;t*=r;}}continue;}
  vd e[6];gau(r*r,c,e);for(int b=0;b<6;b++){vd t=e[b];for(int p=0;p<np;p++){M[p][b]=m==0?t:M[p][b]+t;t*=r;}}}}
static void field(const double v[2][NP],double o[2][NP]){const double c=4*M_PI*M_PI*par.rate;memset(o,0,sizeof(double)*2*NP);
  for(int i=0;i<N-1;i++){vd sx=V(0),sy=V(0);for(int j0=(i+1)/8*8;j0<N;j0+=8){__mmask8 mk=0xff;if(j0<=i)mk&=0xff<<(i+1-j0);if(j0+8>N)mk&=0xff>>(j0+8-N);
      vd dx=v[0][i]-vload(v[0]+j0),dy=v[1][i]-vload(v[1]+j0);dx-=vround(dx);dy-=vround(dy);vd X[2][6],Y[2][6];moms<2>(dx,c,X);moms<2>(dy,c,Y);
      vd gx=V(0),gy=V(0);for(int b=0;b<6;b++){gx+=SP[b]*(X[1][b]*Y[0][b]);gy+=SP[b]*(X[0][b]*Y[1][b]);}
      gx=sel(mk,gx*(-M_PI/156),V(0));gy=sel(mk,gy*(-M_PI/156),V(0));sx+=gx;sy+=gy;vstore(o[0]+j0,vload(o[0]+j0)-gx);vstore(o[1]+j0,vload(o[1]+j0)-gy);}
    o[0][i]+=hsum(sx);o[1][i]+=hsum(sy);}}
static long NIT=0,NST=0;
#ifndef DBG
#define DBG 0
#endif
#ifndef NSEC
#define NSEC 8
#endif
#ifndef GO
#define GO 6
#endif
#ifndef TOL
#define TOL 1e-12
#endif
// one inverse Euler step: x with x + h D(x) = t; o = D(x), its input is the starting guess
// Anderson steps whose secant pairs (dx, dr) carry over from one Euler step to the next (the residual map changes only by a shift)
struct Sec{static constexpr int MX=NSEC;AL double dx[MX][2][NP],dr[MX][2][NP],G[MX][MX];int n=0,at=0;
  void add(const double x[2][NP],const double r[2][NP],const double px[2][NP],const double pr[2][NP]){double*a=dx[at][0],*b=dr[at][0];const double*x0=x[0],*r0=r[0],*p0=px[0],*q0=pr[0];_Pragma("omp simd") for(int j=0;j<2*NP;j++){a[j]=x0[j]-p0[j];b[j]=r0[j]-q0[j];}
    n=std::min(n+1,MX);for(int i=0;i<n;i++){double t=0;const double*c=dr[i][0];_Pragma("omp simd reduction(+:t)") for(int j=0;j<2*NP;j++)t+=b[j]*c[j];G[at][i]=G[i][at]=t;}at=(at+1)%MX;}
  // x += r - sum c (dx+dr), c = argmin |r - sum c dr|
  void step(double x[2][NP],const double r[2][NP]){double A[MX][MX],c[MX];for(int i=0;i<n;i++){double t=0;const double*b=dr[i][0],*r0=r[0];_Pragma("omp simd reduction(+:t)") for(int j=0;j<2*NP;j++)t+=b[j]*r0[j];c[i]=t/sqrt(G[i][i]);for(int j=0;j<n;j++)A[i][j]=G[i][j]/sqrt(G[i][i]*G[j][j]);A[i][i]+=1e-10;}
    for(int k=0;k<n;k++)for(int i=k+1;i<n;i++){double f=A[i][k]/A[k][k];for(int j=k;j<n;j++)A[i][j]-=f*A[k][j];c[i]-=f*c[k];}for(int k=n-1;k>=0;k--){for(int j=k+1;j<n;j++)c[k]-=A[k][j]*c[j];c[k]/=A[k][k];}
    double*x0=x[0];const double*r0=r[0];_Pragma("omp simd") for(int j=0;j<2*NP;j++)x0[j]+=r0[j];for(int i=0;i<n;i++){double f=c[i]/sqrt(G[i][i]);const double*a=dx[i][0],*b=dr[i][0];_Pragma("omp simd") for(int j=0;j<2*NP;j++)x0[j]-=f*(a[j]+b[j]);}}};
static void inv1(const double t[2][NP],double x[2][NP],double o[2][NP],double h,Sec&S){AL double r[2][NP],pr[2][NP],px[2][NP];
  for(int a=0;a<2;a++)for(int j=0;j<NP;j++)x[a][j]=t[a][j]-h*o[a][j];
  double ep=0;for(int it=0;it<160;it++){field(x,o);double e=0;for(int a=0;a<2;a++)for(int j=0;j<NP;j++){r[a][j]=j<N?t[a][j]-h*o[a][j]-x[a][j]:0;e=std::max(e,fabs(r[a][j]));}NIT++;
    if(it&&e>1e-13)S.add(x,r,px,pr);memcpy(px,x,sizeof px);memcpy(pr,r,sizeof pr);if(DBG)printf("%d:%.1e ",it,e);
    if(S.n)S.step(x,r);else for(int a=0;a<2;a++)for(int j=0;j<N;j++)x[a][j]+=r[a][j];
    if(e<TOL)break;if(it>0){double q=e/ep;if(q<.1&&e*q<1e-14)break;}ep=e;}
  if(DBG){printf("\n");fflush(stdout);}for(int a=0;a<2;a++)for(int j=0;j<N;j++)o[a][j]=(t[a][j]-x[a][j])/h;NST++;}
// starting guess for D at the next step from the last ones
struct Guess{static constexpr int MX=6;AL double h[MX][2][NP];int n=0,at=0;void push(const double o[2][NP]){memcpy(h[at],o,sizeof h[0]);at=(at+1)%MX;n++;}
  void get(double o[2][NP]){int m=std::min(n,GO);memset(o,0,sizeof(double)*2*NP);double c=1;for(int k=0;k<m;k++){c*=double(m-k)/(k+1);const double*u=h[(at-1-k+2*MX)%MX][0];double f=k&1?-c:c,*o0=o[0];_Pragma("omp simd") for(int j=0;j<2*NP;j++)o0[j]+=f*u[j];}}};
static void setW(Pos&z){for(int i=0;i<N;i++)for(int a=0;a<2;a++)for(int j=0;j<=i;j++)for(int b=0;b<2;b++){double t=dot(z.g[a][i],z.g[b][j]);z.W[a][b][i][j]=t;z.W[b][a][j][i]=t;}}
// second-order pair functions of the displacement
IN vd vmn(vd a,double b){return (vd)_mm512_min_pd((__m512d)a,_mm512_set1_pd(b));} IN vd vmx(vd a,double b){return (vd)_mm512_max_pd((__m512d)a,_mm512_set1_pd(b));} // arguments beyond the range take a slow scalar path
struct H{vd v,x,y,xx,xy,yy;};
IN H operator+(H a,const H&b){a.v+=b.v;a.x+=b.x;a.y+=b.y;a.xx+=b.xx;a.xy+=b.xy;a.yy+=b.yy;return a;} IN H operator*(H a,double s){a.v*=s;a.x*=s;a.y*=s;a.xx*=s;a.xy*=s;a.yy*=s;return a;}
IN H operator+(H a,double s){a.v+=s;return a;} IN H operator-(const H&a,const H&b){return a+b*(-1.);}
IN H operator*(const H&a,const H&b){return H{a.v*b.v,a.x*b.v+a.v*b.x,a.y*b.v+a.v*b.y,a.xx*b.v+2*a.x*b.x+a.v*b.xx,a.xy*b.v+a.x*b.y+a.y*b.x+a.v*b.xy,a.yy*b.v+2*a.y*b.y+a.v*b.yy};}
IN H fun(const H&a,vd f,vd f1,vd f2){return H{f,f1*a.x,f1*a.y,f1*a.xx+f2*a.x*a.x,f1*a.xy+f2*a.x*a.y,f1*a.yy+f2*a.y*a.y};}
IN H sel(__mmask8 m,const H&a,const H&b){return H{sel(m,a.v,b.v),sel(m,a.x,b.x),sel(m,a.y,b.y),sel(m,a.xx,b.xx),sel(m,a.xy,b.xy),sel(m,a.yy,b.yy)};}
IN vd val(const H&a){return a.v;} IN void cst(H&r,double s){r=H{V(s),V(0),V(0),V(0),V(0),V(0)};} IN void var(H&r,vd d,int k){cst(r,0);r.v=d;(k?r.y:r.x)=V(1);}
IN H Exp(const H&a){vd e=vexp(a.v);return fun(a,e,e,e);} IN H Sqrt(const H&a){vd s=vsqrt(a.v),i=1/s;return fun(a,s,.5*i,-.25*i*i*i);} IN H Inv(const H&a){vd i=1/a.v;return fun(a,i,-i*i,2*i*i*i);}
IN vd Expc(vd a){return vexp(vmx(a,-700.));} IN H Expc(const H&a){vd e=vexp(vmx(a.v,-700.));return fun(a,e,e,e);}
IN H Sin(const H&a){vd s=vsin(a.v),c=vcos(a.v);return fun(a,s,c,-s);}
IN vd verfc(vd a){a=vmn(a,26.);return (vd)_ZGVeN8v_erfc((__m512d)a);} extern "C" __m512d _ZGVeN8v_erf(__m512d); IN vd verf(vd a){return (vd)_ZGVeN8v_erf((__m512d)a);}
IN vd Erf(vd a){return verf(a);} IN vd Erfc(vd a){return verfc(a);}
IN H Erf(const H&a){vd e=M_2_SQRTPI*vexp(vmx(-a.v*a.v,-700.));return fun(a,verf(a.v),e,-2*a.v*e);} IN H Erfc(const H&a){vd e=-M_2_SQRTPI*vexp(vmx(-a.v*a.v,-700.));return fun(a,verfc(a.v),e,-2*a.v*e);}
template<class Q> IN Q polyc(const Q&r,const Q&cut3,const double*c,int n){Q v;cst(v,c[n-1]);for(int i=n-2;i>=0;i--)v=v*r+c[i];return cut3*v;}
struct Out{double v,tr;AL double gq[2][NP];}; // value, half-contracted Hessian trace, gradient in the current positions
IN void put(Out&o,int i,int j0,const H&f,vd Kxx,vd Kxy,vd Kyy){ // half of an ordered pair sum
  o.v+=.5*hsum(f.v);o.gq[0][i]+=hsum(f.x);o.gq[1][i]+=hsum(f.y);o.tr+=.5*hsum(f.xx*Kxx+2*f.xy*Kxy+f.yy*Kyy);}
IN void put(Out&o,int,int,vd f,vd,vd,vd){o.v+=hsum(f);} // value only: pairs i<j
struct MP{int a,b;double p,m;};static std::vector<MP> MPV;
static void modeval(const double q[2][NP],Out&o){static thread_local AL double pc[2][40][NP],ps[2][40][NP];int mx=1;for(auto&t:MPV)mx=std::max(mx,std::max(t.a,t.b));
  for(int a=0;a<2;a++){for(int j=0;j<NP;j+=8){vd p=vload(q[a]+j)*(2*M_PI);vd c=vcos(p),s=vsin(p),x=c,y=s;__mmask8 mk=j+8<=N?0xff:0xff>>(j+8-N);vstore(pc[a][0]+j,sel(mk,V(1),V(0)));vstore(ps[a][0]+j,V(0));
      for(int k=1;k<=mx;k++){vstore(pc[a][k]+j,sel(mk,x,V(0)));vstore(ps[a][k]+j,sel(mk,y,V(0)));vd t=x*c-y*s;y=x*s+y*c;x=t;}}}
  double v=0;for(auto&t:MPV){const double*ca=pc[0][t.a],*sa=ps[0][t.a],*cb=pc[1][t.b],*sb=ps[1][t.b];vd cc=V(0),ss=cc,cs=cc,sc=cc;for(int j=0;j<NP;j+=8){vd A=vload(ca+j),B=vload(sa+j),C=vload(cb+j),S=vload(sb+j);cc+=A*C;ss+=B*S;cs+=A*S;sc+=B*C;}
    double w=hsum(cc),x=hsum(ss),y=hsum(cs),z=hsum(sc);v+=t.p*((w-x)*(w-x)+(y+z)*(y+z)-N)+t.m*((w+x)*(w+x)+(z-y)*(z-y)-N);}o.v+=v;}
static void modeinit(){MPV.clear();std::map<std::pair<int,int>,int> I;for(int k=0;k<par.nm;k++){int a=(int)par.m[k][0],b=(int)par.m[k][1];bool same=(a>=0)==(b>=0)||!a||!b;a=abs(a);b=abs(b);auto it=I.find({a,b});if(it==I.end()){it=I.insert({{a,b},(int)MPV.size()}).first;MPV.push_back({a,b,0,0});}(same?MPV[it->second].p:MPV[it->second].m)+=par.cm[k];}}
template<bool jet> static void modes(const double q[2][NP],const Pos*z,int nm,const double(*m)[2],const double*c,bool spin,Out&o){
  static thread_local AL double pc[2][40][NP],ps[2][40][NP],HH[2][2][NP][NP];int mx=0;for(int k=0;k<nm;k++)mx=std::max(mx,(int)std::max(fabs(m[k][0]),fabs(m[k][1])));
  for(int a=0;a<2;a++){for(int j=0;j<NP;j++){pc[a][0][j]=1;ps[a][0][j]=0;}for(int j=0;j<NP;j+=8){vd p=vload(q[a]+j)*(2*M_PI);vstore(pc[a][1]+j,vcos(p));vstore(ps[a][1]+j,vsin(p));}
    for(int k=2;k<=mx;k++)for(int j=0;j<NP;j++){pc[a][k][j]=pc[a][k-1][j]*pc[a][1][j]-ps[a][k-1][j]*ps[a][1][j];ps[a][k][j]=pc[a][k-1][j]*ps[a][1][j]+ps[a][k-1][j]*pc[a][1][j];}}
  if(jet)memset(HH,0,sizeof HH);
  for(int k=0;k<nm;k++){int a=abs((int)m[k][0]),b=abs((int)m[k][1]);double sa=m[k][0]<0?-1:1,sb=m[k][1]<0?-1:1;AL double C[NP],S[NP];double c0=0,s0=0;
    _Pragma("omp simd reduction(+:c0,s0)") for(int j=0;j<N;j++){double ca=pc[0][a][j],za=sa*ps[0][a][j],cb=pc[1][b][j],zb=sb*ps[1][b][j],e=spin&&j>=NUP?-1.:1.;C[j]=e*(ca*cb-za*zb);S[j]=e*(ca*zb+za*cb);c0+=C[j];s0+=S[j];}
    o.v+=c[k]*(c0*c0+s0*s0-N);
    if(jet){double kx=2*M_PI*m[k][0],ky=2*M_PI*m[k][1],cc=2*c[k];for(int j=0;j<N;j++){double g=cc*(-c0*S[j]+s0*C[j]);o.gq[0][j]+=g*kx;o.gq[1][j]+=g*ky;}
      double t=0;for(int j=0;j<N;j++){double w=kx*kx*z->W[0][0][j][j]+2*kx*ky*z->W[0][1][j][j]+ky*ky*z->W[1][1][j][j];t-=w*(c0*C[j]+s0*S[j]);}o.tr+=cc*t;
      // 2c (grad C grad C^T + grad S grad S^T) : W, summed over modes in HH first (j<=i, four modes at a time)
      static thread_local AL double BC[4][NP],BS[4][NP];static thread_local double BK[4][3];int e=k&3;memcpy(BC[e],C,sizeof C);memcpy(BS[e],S,sizeof S);BK[e][0]=cc*kx*kx;BK[e][1]=cc*kx*ky;BK[e][2]=cc*ky*ky;
      if(e==3||k==nm-1){for(int r=e+1;r<4;r++){memset(BC[r],0,sizeof BC[r]);memset(BS[r],0,sizeof BS[r]);BK[r][0]=BK[r][1]=BK[r][2]=0;}
        for(int i=0;i<N;i++){vd ci[4],si[4],kk[4][3];for(int r=0;r<4;r++){ci[r]=V(BC[r][i]);si[r]=V(BS[r][i]);for(int t=0;t<3;t++)kk[r][t]=V(BK[r][t]);}double*h0=HH[0][0][i],*h1=HH[0][1][i],*h2=HH[1][1][i];
          for(int j=0;j<=i;j+=8){vd x=vload(h0+j),y=vload(h1+j),w=vload(h2+j);for(int r=0;r<4;r++){vd u=ci[r]*vload(BC[r]+j)+si[r]*vload(BS[r]+j);x+=kk[r][0]*u;y+=kk[r][1]*u;w+=kk[r][2]*u;}vstore(h0+j,x);vstore(h1+j,y);vstore(h2+j,w);}}}}}
  if(jet){double t=0;for(int i=0;i<N;i++)for(int j=0;j<=i;j++)t+=(i==j?1:2)*(HH[0][0][i][j]*z->W[0][0][i][j]+HH[0][1][i][j]*(z->W[0][1][i][j]+z->W[1][0][i][j])+HH[1][1][i][j]*z->W[1][1][i][j]);o.tr+=t;}}
template<class Q> IN Q radial(const Q&dx,const Q&dy,double g){Q sx=Sin(dx*M_PI),sy=Sin(dy*M_PI);Q d2=(sx*sx+sy*sy)*(par.L*par.L/(M_PI*M_PI));return Sqrt(d2)*Expc(d2*(-par.ar*par.ar))*g;}
// all scalar factors that live at positions q; base says whether the Slater-Jastrow part is included (deepest layer)
template<class Q> static void scalars(const double q[2][NP],const Pos*z,bool level0,bool base,Out&o,double sr){
  constexpr bool jet=std::is_same_v<Q,H>;const Par&p=par;const double L=p.L;
  for(int i=0;i<N;i++)for(int j0=jet?0:i/8*8;j0<N;j0+=8){__mmask8 off=0,same=0;for(int k=0;k<8;k++){int j=j0+k;if(j<N&&(jet?j!=i:j>i)){off|=1<<k;if((j<NUP)==(i<NUP))same|=1<<k;}}if(!off)continue;__mmask8 anti=off&~same;
    vd dx=q[0][i]-vload(q[0]+j0),dy=q[1][i]-vload(q[1]+j0);dx-=vround(dx);dy-=vround(dy);dx=sel(off,dx,V(.01));dy=sel(off,dy,V(.01));Q X,Y,zz;var(X,dx,0);var(Y,dy,1);cst(zz,0);
    vd Kxx=V(0),Kxy=V(0),Kyy=V(0);if(jet){
      for(int k=0;k<8;k++){int j=j0+k;if(j>=N)continue;Kxx[k]=z->W[0][0][i][i]-2*z->W[0][0][i][j]+z->W[0][0][j][j];Kyy[k]=z->W[1][1][i][i]-2*z->W[1][1][i][j]+z->W[1][1][j][j];Kxy[k]=z->W[0][1][i][i]-z->W[0][1][i][j]-z->W[1][0][i][j]+z->W[0][1][j][j];}}
    Q f=zz;
    {Q r=radial(X,Y,1.);f=f+sel(same,r*(sr*p.gr[0]),sel(anti,r*(sr*p.gr[1]),zz));}
    if(!level0){Q r2=X*X+Y*Y,s=Sqrt(r2),d=s*L,id=Inv(s);
      Q w=zz;for(int j=0;j<p.nW;j++)w=w+Erf(d*p.cW[j])*(p.sW[j]/L);w=w*id;
      Q e=(Erf(s*p.alpha)-Erf(s*p.eta0))*id;for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)if(a||b){Q xa=X+(double)a,yb=Y+(double)b;Q t=Sqrt(xa*xa+yb*yb);e=e+Erfc(t*p.eta0)*Inv(t);}
      f=f+sel(off,w+e*p.pP,zz);
      if(base){__mmask8 in=lt(val(d),V(p.Lc))&off;if(in){Q t=d+(-p.Lc);Q c3=sel(in,t*t*t,zz);f=f+sel(same,polyc(d,c3,p.u[0],p.nu),sel(anti,polyc(d,c3,p.u[1],p.nu),zz));}}}
    put(o,i,j0,f,Kxx,Kxy,Kyy);}
}
// bounded three-electron term: sum_i sum_cd S3[c][d] U_ic.U_id, U = V/sqrt(1+|V|^2/4), V_ic = (L/rs) sum_j (gradient-like Gaussian vector), c = 6*spin + width
// with a limit the exponent w of each electron enters as tcap tanh(w/tcap)
IN double lim(double w,double&f1,double&f2){const double c=par.tcap;f1=1;f2=0;if(!(c>0))return w;double t=tanh(w/c);f1=1-t*t;f2=-2*t*f1/c;return c*t;}
static void three(const double q[2][NP],const Pos*z,Out&o){const Par&p=par;const double c=4*M_PI*M_PI*p.rate,sc=p.L/p.rs;const bool jet=z;
  static thread_local AL double Vv[N][24];if(!jet)memset(Vv,0,sizeof Vv);static thread_local AL double G[24][2][NP],GW[24][2][NP];
  for(int i=0;i<N;i++){double tV[24]={};if(jet){memset(G,0,sizeof G);memset(Vv[i],0,sizeof Vv[i]);}
    for(int j0=jet?0:(i+1)/8*8;j0<N;j0+=8){__mmask8 off=0,same=0;for(int k=0;k<8;k++){int j=j0+k;if(j<N&&(jet?j!=i:j>i)){off|=1<<k;if((j<NUP)==(i<NUP))same|=1<<k;}}if(!off)continue;__mmask8 ms[2]={same,(__mmask8)(off&~same)};
      vd dx=q[0][i]-vload(q[0]+j0),dy=q[1][i]-vload(q[1]+j0);dx-=vround(dx);dy-=vround(dy);
      if(!jet){vd X[2][6],Y[2][6];moms<2>(dx,c,X);moms<2>(dy,c,Y);for(int b=0;b<6;b++){vd f[2]={sc*(X[1][b]*Y[0][b]),sc*(X[0][b]*Y[1][b])};for(int s=0;s<2;s++)if(ms[s])for(int a=0;a<2;a++){vd t=sel(ms[s],f[a],V(0));int m=2*(6*s+b)+a;Vv[i][m]+=hsum(t);AL double u[8];vstore(u,t);for(int k=0;k<8;k++)if(ms[s]>>k&1)Vv[j0+k][m]-=u[k];}}}
      else{vd X[4][6],Y[4][6];moms<4>(dx,c,X);moms<4>(dy,c,Y);vd Kxx=V(0),Kxy=V(0),Kyy=V(0);
        for(int k=0;k<8;k++){int j=j0+k;if(j>=N)continue;Kxx[k]=z->W[0][0][i][i]-2*z->W[0][0][i][j]+z->W[0][0][j][j];Kyy[k]=z->W[1][1][i][i]-2*z->W[1][1][i][j]+z->W[1][1][j][j];Kxy[k]=z->W[0][1][i][i]-z->W[0][1][i][j]-z->W[1][0][i][j]+z->W[0][1][j][j];}
        for(int b=0;b<6;b++){double B=c*BETA[b],e=-2*B;vd X0=X[0][b],X1=X[1][b],Y0=Y[0][b],Y1=Y[1][b],XP=X0+e*X[2][b],YP=Y0+e*Y[2][b],X2=3*e*X1+e*e*X[3][b],Y2=3*e*Y1+e*e*Y[3][b];
          vd f[2]={X1*Y0,X0*Y1},fx[2]={XP*Y0,e*X1*Y1},fy[2]={e*X1*Y1,X0*YP},l[2]={X2*Y0*Kxx+2*e*XP*Y1*Kxy+e*X1*YP*Kyy,e*XP*Y1*Kxx+2*e*X1*YP*Kxy+X0*Y2*Kyy};
          for(int s=0;s<2;s++)if(ms[s])for(int a=0;a<2;a++){int m=2*(6*s+b)+a;Vv[i][m]+=sc*hsum(sel(ms[s],f[a],V(0)));tV[m]+=sc*hsum(sel(ms[s],l[a],V(0)));vd gx=sc*sel(ms[s],fx[a],V(0)),gy=sc*sel(ms[s],fy[a],V(0));
            vstore(G[m][0]+j0,vload(G[m][0]+j0)-gx);vstore(G[m][1]+j0,vload(G[m][1]+j0)-gy);G[m][0][i]+=hsum(gx);G[m][1][i]+=hsum(gy);}}}}
    if(!jet)continue;
    const double*v=Vv[i];double U[24],sq[12],P[24],J2[12][2][2];for(int k=0;k<12;k++){double r=1/sqrt(1+(v[2*k]*v[2*k]+v[2*k+1]*v[2*k+1])/4);sq[k]=r;for(int a=0;a<2;a++){U[2*k+a]=r*v[2*k+a];for(int b=0;b<2;b++)J2[k][a][b]=(a==b)*r-v[2*k+a]*v[2*k+b]*r*r*r/4;}}
    double wi=0,f1,f2;for(int k=0;k<12;k++)for(int a=0;a<2;a++){double t=0;for(int d=0;d<12;d++)t+=2*p.S3[k][d]*U[2*d+a];P[2*k+a]=t;wi+=.5*t*U[2*k+a];}
    o.v+=lim(wi,f1,f2);
    static thread_local double M[24][24];
    // rows of G times W: only electrons within reach matter, but the matrix is small
    for(int m=0;m<24;m++)for(int b=0;b<2;b++){double*w=GW[m][b];memset(w,0,sizeof(double)*NP);for(int a=0;a<2;a++){const double*g=G[m][a];int j=0;for(;j+4<=N;j+=4){vd g0=V(g[j]),g1=V(g[j+1]),g2=V(g[j+2]),g3=V(g[j+3]);for(int k=0;k<N;k+=8)vstore(w+k,vload(w+k)+g0*vload(z->W[a][b][j]+k)+g1*vload(z->W[a][b][j+1]+k)+g2*vload(z->W[a][b][j+2]+k)+g3*vload(z->W[a][b][j+3]+k));}
        for(;j<N;j++){vd g0=V(g[j]);for(int k=0;k<N;k+=8)vstore(w+k,vload(w+k)+g0*vload(z->W[a][b][j]+k));}}}
    for(int m=0;m<24;m++)for(int n=0;n<=m;n++){vd t=V(0);for(int b=0;b<2;b++)for(int k=0;k<N;k+=8)t+=vload(GW[m][b]+k)*vload(G[n][b]+k);M[m][n]=M[n][m]=hsum(t);}
    double tr=0,gm[24];for(int k=0;k<12;k++){double g[2];for(int b=0;b<2;b++){g[b]=gm[2*k+b]=P[2*k]*J2[k][0][b]+P[2*k+1]*J2[k][1][b];tr+=g[b]*tV[2*k+b];int m=2*k+b;for(int a=0;a<2;a++)for(int j=0;j<N;j++)o.gq[a][j]+=f1*g[b]*G[m][a][j];}
      double r=sq[k],r3=r*r*r/4,r5=.1875*r*r*r*r*r;for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int e=0;e<2;e++)tr+=P[2*k+a]*M[2*k+b][2*k+e]*(-r3*((a==b)*v[2*k+e]+(a==e)*v[2*k+b]+(b==e)*v[2*k+a])+r5*v[2*k+a]*v[2*k+b]*v[2*k+e]);
      for(int d=0;d<12;d++){double w=2*p.S3[k][d];if(w==0)continue;for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int e=0;e<2;e++)tr+=w*J2[k][a][b]*M[2*k+b][2*d+e]*J2[d][a][e];}}
    tr*=f1;if(f2!=0)for(int m=0;m<24;m++)for(int n=0;n<24;n++)tr+=f2*gm[m]*M[m][n]*gm[n];
    o.tr+=tr;}
  if(!jet){double t=0;for(int i=0;i<N;i++){double U[2][12];for(int k=0;k<12;k++){double x=Vv[i][2*k],y=Vv[i][2*k+1],r=1/sqrt(1+(x*x+y*y)/4);U[0][k]=r*x;U[1][k]=r*y;}double w=0,f1,f2;for(int k=0;k<12;k++)for(int d=0;d<12;d++)w+=p.S3[k][d]*(U[0][k]*U[0][d]+U[1][k]*U[1][d]);t+=lim(w,f1,f2);}o.v+=t;}}
template<class S> static void slater(const double q[2][NP],const Pos*z,S&out,double&sign){ // backflow, cap and determinants, in bohr
  constexpr bool jet=std::is_same_v<S,J>;const Par&p=par;const double L=p.L;static thread_local S y[N][DIM];static thread_local AL double E[2][N2+8][D];
  for(int i=0;i<N;i++){double F[2]={0,0},lp[2]={0,0};AL double row[2][2][NP];if(jet)memset(row,0,sizeof row);
    for(int j0=0;j0<N;j0+=8){__mmask8 off=0,same=0;for(int k=0;k<8;k++){int j=j0+k;if(j<N&&j!=i){off|=1<<k;if((j<NUP)==(i<NUP))same|=1<<k;}}if(!off)continue;__mmask8 anti=off&~same;
      vd dx=q[0][i]-vload(q[0]+j0),dy=q[1][i]-vload(q[1]+j0);dx-=vround(dx);dy-=vround(dy);dx=sel(off,dx,V(.01));dy=sel(off,dy,V(.01));
      if constexpr(jet){H X,Y,zz;var(X,dx,0);var(Y,dy,1);cst(zz,0);H d=Sqrt(X*X+Y*Y)*L;__mmask8 in=lt(d.v,V(p.Lc))&off;if(!in)continue;H t=d+(-p.Lc);H c3=sel(in,t*t*t,zz);
        H e=sel(same,polyc(d,c3,p.eta[0],p.neta),sel(anti,polyc(d,c3,p.eta[1],p.neta),zz));H f[2]={e*X*L,e*Y*L};
        vd Kxx=V(0),Kxy=V(0),Kyy=V(0);for(int k=0;k<8;k++){int j=j0+k;if(j>=N)continue;Kxx[k]=z->W[0][0][i][i]-2*z->W[0][0][i][j]+z->W[0][0][j][j];Kyy[k]=z->W[1][1][i][i]-2*z->W[1][1][i][j]+z->W[1][1][j][j];Kxy[k]=z->W[0][1][i][i]-z->W[0][1][i][j]-z->W[1][0][i][j]+z->W[0][1][j][j];}
        for(int a=0;a<2;a++){F[a]+=hsum(f[a].v);lp[a]+=hsum(f[a].xx*Kxx+2*f[a].xy*Kxy+f[a].yy*Kyy);vstore(row[a][0]+j0,vload(row[a][0]+j0)-f[a].x);vstore(row[a][1]+j0,vload(row[a][1]+j0)-f[a].y);row[a][0][i]+=hsum(f[a].x);row[a][1][i]+=hsum(f[a].y);}}
      else{vd d=vsqrt(dx*dx+dy*dy)*L;__mmask8 in=lt(d,V(p.Lc))&off;if(!in)continue;vd t=d-p.Lc,c3=sel(in,t*t*t,V(0));vd e=sel(same,polyc(d,c3,p.eta[0],p.neta),sel(anti,polyc(d,c3,p.eta[1],p.neta),V(0)));F[0]+=hsum(e*dx)*L;F[1]+=hsum(e*dy)*L;}}
    S fj[2];for(int a=0;a<2;a++){if constexpr(jet){J&Y=y[i][a];memset(&Y,0,sizeof Y);Y.v=F[a];Y.l=lp[a];for(int b=0;b<2;b++)for(int j=0;j<N;j++){double c=row[a][b][j];if(c==0)continue;const double*g=z->g[b][j];Y.l+=c*z->l[b][j];LP Y.g[q]+=c*g[q];}fj[a]=Y;
        Y.v+=L*q[a][i];Y.l+=L*z->l[a][i];const double*g=z->g[a][i];LP Y.g[q]+=L*g[q];}else{y[i][a]=F[a]+L*q[a][i];fj[a]=F[a];}}
    if(p.capw!=0){S w=(fj[0]*fj[0]+fj[1]*fj[1])*(.5*p.capw);double v=val(w),t=v-4,f=v,f1=1,f2=0;if(t>0){double u=1+t*t/16,s=1/sqrt(u);f=4+t*s;f1=s*s*s;f2=-3*t/16*s*s*s*s*s;}
      if constexpr(jet)axpy(out,1,fun(w,f,f1,f2));else out+=f;}}
  pwdet<MM>(kvf,(NUP-1)/2,0,NUP,y,out,sign);if constexpr(NDN>0)pwdet<MM>(kvf,(NDN-1)/2,NUP,NDN,y,out,sign);}
static void logval(const double*x,double&out,double&sign){const Par&p=par;AL double q[2][NP]={},o[2][NP]={},t[2][NP];sign=1;Out S;S.v=0;
  for(int i=0;i<N;i++)for(int a=0;a<2;a++)q[a][i]=x[2*i+a]/p.L;
  scalars<vd>(q,nullptr,true,false,S,1.);
  for(int l=0;l<p.layers;l++){bool last=l==p.layers-1;Guess G;Sec K;for(int s=0;s<8;s++){memcpy(t,q,sizeof q);G.get(o);inv1(t,q,o,p.h,K);G.push(o);}
    scalars<vd>(q,nullptr,false,last,S,last?-1.:0.);
    double g=0;field(q,o);for(int i=0;i<N;i++)g+=o[0][i]*o[0][i]+o[1][i]*o[1][i];S.v-=p.kD*g;
    modeval(q,S);if(p.three)three(q,nullptr,S);}
  modes<false>(q,nullptr,p.nms/2,p.ms,p.cms,false,S);modes<false>(q,nullptr,p.nms/2,p.ms+p.nms/2,p.cms+p.nms/2,true,S);
  out=S.v;slater<double>(q,nullptr,out,sign);}
// jets of the inverse step: z holds the jets of t on input, of x on output
static void invjet(Pos&z,const double x[2][NP],double h){const double c=4*M_PI*M_PI*par.rate;constexpr int SA=(N2+7)/8*8;static thread_local AL double A[N2][SA],T[2][2][NP][NP];static thread_local AL double HX[2][3][NP][NP];
  memset(A,0,sizeof A);
  for(int i=0;i<N;i++){double s[3]={0,0,0};for(int j0=0;j0<N;j0+=8){__mmask8 off=0;for(int k=0;k<8;k++)if(j0+k<N&&j0+k!=i)off|=1<<k;vd dx=x[0][i]-vload(x[0]+j0),dy=x[1][i]-vload(x[1]+j0);dx-=vround(dx);dy-=vround(dy);
      vd X[4][6],Y[4][6];moms<4>(dx,c,X);moms<4>(dy,c,Y);vd gxx=V(0),gxy=V(0),gyy=V(0),h1=V(0),h2=V(0),h3=V(0),h4=V(0);
      for(int b=0;b<6;b++){double B=c*BETA[b],w=SP[b]*(-M_PI/156)*h;vd X0=X[0][b],X1=X[1][b],Y0=Y[0][b],Y1=Y[1][b],XP=X0-2*B*X[2][b],YP=Y0-2*B*Y[2][b],X2=-6*B*X1+4*B*B*X[3][b],Y2=-6*B*Y1+4*B*B*Y[3][b];
        gxx+=w*(XP*Y0);gxy+=w*(-2*B)*(X1*Y1);gyy+=w*(X0*YP); h1+=w*(X2*Y0);h2+=w*(-2*B)*(XP*Y1);h3+=w*(-2*B)*(X1*YP);h4+=w*(X0*Y2);}
      // third derivatives of the pair potential: h1=xxx h2=xxy h3=xyy h4=yyy
      gxx=sel(off,gxx,V(0));gxy=sel(off,gxy,V(0));gyy=sel(off,gyy,V(0));AL double a[3][8];vstore(a[0],gxx);vstore(a[1],gxy);vstore(a[2],gyy);
      for(int k=0;k<8;k++){int j=j0+k;if(j>=N)break;A[2*i][2*j]-=a[0][k];A[2*i][2*j+1]-=a[1][k];A[2*i+1][2*j]-=a[1][k];A[2*i+1][2*j+1]-=a[2][k];for(int r=0;r<3;r++)s[r]+=a[r][k];}
      vstore(HX[0][0][i]+j0,sel(off,h1,V(0)));vstore(HX[0][1][i]+j0,sel(off,h2,V(0)));vstore(HX[0][2][i]+j0,sel(off,h3,V(0)));vstore(HX[1][2][i]+j0,sel(off,h4,V(0)));}
    A[2*i][2*i]+=1+s[0];A[2*i][2*i+1]+=s[1];A[2*i+1][2*i]+=s[1];A[2*i+1][2*i+1]+=1+s[2];}
  double*R[N2];for(int i=0;i<N;i++)for(int a=0;a<2;a++)R[2*i+a]=z.g[a][i];
  constexpr int B=8;auto upd=[](double*u,double*const*v,const double*f,int q0,int q1){q0&=~7;for(int q=q0;q<q1;q+=8){vd t=vload(u+q);for(int e=0;e<B;e++)t-=f[e]*vload(v[e]+q);vstore(u+q,t);}};
  static thread_local AL double ZR[SA>D?SA:D];memset(ZR,0,sizeof ZR);
  for(int k0=0;k0<N2;k0+=B){int k1=std::min(k0+B,N2);double*pa[B],*pr[B];for(int e=0;e<B;e++){pa[e]=k0+e<N2?A[k0+e]:ZR;pr[e]=k0+e<N2?R[k0+e]:ZR;}
    for(int k=k0;k<k1;k++){double id=1/A[k][k];for(int r=k+1;r<k1;r++){double f=A[r][k]*=id;double*__restrict u=A[r];const double*v=A[k];_Pragma("omp simd") for(int q=k+1;q<N2;q++)u[q]-=f*v[q];double*__restrict g=R[r];const double*w=R[k];LP g[q]-=f*w[q];}}
    for(int r=k1;r<N2;r++){double f[B]={};double*u=A[r];for(int k=k0;k<k1;k++){double t=u[k];for(int e=k0;e<k;e++)t-=f[e-k0]*A[e][k];f[k-k0]=t/A[k][k];}upd(u,pa,f,k1,N2);for(int k=k0;k<k1;k++)u[k]=f[k-k0];upd(R[r],pr,f,0,D);}}
  for(int k1=N2;k1>0;){int k0=(k1-1)/B*B;double*pr[B];for(int e=0;e<B;e++)pr[e]=k0+e<N2?R[k0+e]:ZR;
    for(int k=k1-1;k>=k0;k--){double*__restrict g=R[k];for(int r=k+1;r<k1;r++){double f=A[k][r];const double*w=R[r];LP g[q]-=f*w[q];}double id=1/A[k][k];LP g[q]*=id;}
    for(int r=0;r<k0;r++){double f[B]={};for(int e=0;k0+e<k1;e++)f[e]=A[r][k0+e];upd(R[r],pr,f,0,D);}k1=k0;}
  setW(z);double b[N2];
  for(int i=0;i<N;i++){double t[2]={0,0};for(int j=0;j<N;j++){double Kxx=z.W[0][0][i][i]-2*z.W[0][0][i][j]+z.W[0][0][j][j],Kyy=z.W[1][1][i][i]-2*z.W[1][1][i][j]+z.W[1][1][j][j],Kxy=z.W[0][1][i][i]-z.W[0][1][i][j]-z.W[1][0][i][j]+z.W[0][1][j][j];
      double xxx=HX[0][0][i][j],xxy=HX[0][1][i][j],xyy=HX[0][2][i][j],yyy=HX[1][2][i][j];t[0]+=xxx*Kxx+2*xxy*Kxy+xyy*Kyy;t[1]+=xxy*Kxx+2*xyy*Kxy+yyy*Kyy;}
    for(int a=0;a<2;a++)b[2*i+a]=z.l[a][i]-t[a];}
  for(int k=0;k<N2;k++)for(int r=k+1;r<N2;r++)b[r]-=A[r][k]*b[k];
  for(int k=N2-1;k>=0;k--){for(int r=k+1;r<N2;r++)b[k]-=A[k][r]*b[r];b[k]/=A[k][k];}
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){z.l[a][i]=b[2*i+a];z.v[a][i]=x[a][i];}}
static void flush(Out&S,const Pos&z,J&out){out.v+=S.v;out.l+=S.tr;for(int a=0;a<2;a++)for(int j=0;j<N;j++){double c=S.gq[a][j];const double*g=z.g[a][j];out.l+=c*z.l[a][j];LP out.g[q]+=c*g[q];}memset(&S,0,sizeof S);}
static void logjet(const double*x,J&out,double&sign){const Par&p=par;static thread_local Pos z,zt;static thread_local Out S;memset(&z,0,sizeof z);memset(&S,0,sizeof S);memset(&out,0,sizeof out);sign=1;AL double q[2][NP],o[2][NP];
  for(int i=0;i<N;i++)for(int a=0;a<2;a++){z.v[a][i]=x[2*i+a]/p.L;z.g[a][i][a*NP+i]=1;z.W[a][a][i][i]=1;}
  scalars<H>(z.v,&z,true,false,S,1.);flush(S,z,out);
  for(int l=0;l<p.layers;l++){bool last=l==p.layers-1;Guess G;Sec K;for(int s=0;s<8;s++){G.get(o);inv1(z.v,q,o,p.h,K);G.push(o);if(s==7)memcpy(&zt,&z,offsetof(Pos,W));invjet(z,q,p.h);}
    // D(x) = (target - x)/h, jets included
    {double c=-p.kD/(p.h*p.h);for(int a=0;a<2;a++)for(int i=0;i<N;i++){double v=zt.v[a][i]-z.v[a][i],l=zt.l[a][i]-z.l[a][i];AL double g[D];const double*u=zt.g[a][i],*w=z.g[a][i];LP g[q]=u[q]-w[q];out.v+=c*v*v;out.l+=c*(2*v*l+2*dot(g,g));LP out.g[q]+=2*c*v*g[q];}}
    scalars<H>(z.v,&z,false,last,S,last?-1.:0.);modes<true>(z.v,&z,p.nm,p.m,p.cm,false,S);if(p.three)three(z.v,&z,S);
    if(last){modes<true>(z.v,&z,p.nms/2,p.ms,p.cms,false,S);modes<true>(z.v,&z,p.nms/2,p.ms+p.nms/2,p.cms+p.nms/2,true,S);}
    flush(S,z,out);}
  slater<J>(z.v,&z,out,sign);
  out.l/=p.L*p.L;double iL=1/p.L;LP out.g[q]*=iL;}
template<class Q,class S> void eval(const double*x,S&o,double&s){if constexpr(std::is_same_v<S,double>)logval(x,o,s);else logjet(x,o,s);}
static void kvinit(){modeinit();for(int i=0;i<par.nk;i++){kvf[2*i]=par.k[i][0];kvf[2*i+1]=par.k[i][1];}}
#include "drive.hpp"
extern "C" double iters(){return NST?(double)NIT/NST:0;}
extern "C" double tfield(const double*x,int n){AL double q[2][NP]={},o[2][NP];for(int i=0;i<N;i++)for(int a=0;a<2;a++)q[a][i]=x[2*i+a]/par.L;double t=0;for(int k=0;k<n;k++){field(q,o);t+=o[0][0];}return t;}
