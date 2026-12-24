// 3D Slater-Jastrow-backflow states (sc, fcc, bcc cells): plane-wave or Gaussian-site determinants, three-body solid harmonics.
#define DIM 3
#include <type_traits>
#include "hv.hpp"
#define NDN (N-NUP)
constexpr int MM=(NUP+7)/8*8;
struct Par{
  double A[9],Ai[9],s; int bcc; double Lc; double u[2][16],eta[2][16]; int nu,neta;
  int nG; double G[128][3],pG[128],qG[128]; int nK; double K[64][3],wK[64];
  int three; double cq[3][5],wf[3],r0;
  int gauss; double alpha; double site[2][256][3];
  int nk; double k[128][3];
} par;
static double kvf[512];
template<class Q> IN Q polyc(const Q&r,const Q&cut3,const double*c,int n){Q v;cst(v,c[n-1]);for(int i=n-2;i>=0;i--)v=v*r+V(1)*c[i];return cut3*v;}
IN P operator+(P a,vd s){a.v+=s;return a;} IN P operator-(P a,vd s){a.v-=s;return a;}
IN void mini(vd*d){const Par&p=par;
  if(p.bcc){vd a[3],b[3],na=V(0),nb=V(0),i=V(1/p.s);for(int k=0;k<3;k++){a[k]=d[k]-p.s*vround(d[k]*i);vd e=d[k]-.5*p.s;b[k]=e-p.s*vround(e*i);na+=a[k]*a[k];nb+=b[k]*b[k];}__mmask8 m=lt(nb,na);for(int k=0;k<3;k++)d[k]=sel(m,b[k],a[k]);}
  else{vd f[3];for(int q=0;q<3;q++)f[q]=vround(d[0]*p.Ai[q]+d[1]*p.Ai[3+q]+d[2]*p.Ai[6+q]);for(int q=0;q<3;q++)d[q]-=f[0]*p.A[q]+f[1]*p.A[3+q]+f[2]*p.A[6+q];}}
// determinant of sum_T exp(-alpha|y-R_I+T|^2) over the bcc cell lattice (cubic + centred), products of 1-D sums
template<class S> void gdet(int sp,int a0,int n,const S(*y)[3],S&out,double&sign){const Par&p=par;constexpr bool jet=!std::is_same_v<S,double>;constexpr int M=MM;
  static thread_local AL double A[M*M],T[M*M],B[M*M],d1[3][M*M],d2[6][M*M],F[3][M*M];const double al=p.alpha,is=1/p.s;
  for(int i=0;i<n;i++)for(int j0=0;j0<n;j0+=8){vd v=V(0),g[3],h[6];for(auto&z:g)z=V(0);for(auto&z:h)z=V(0);
    for(int c=0;c<2;c++){vd t[3][3];for(int a=0;a<3;a++){AL double R[8];for(int q=0;q<8;q++)R[q]=j0+q<n?p.site[sp][j0+q][a]:0;vd d=val(y[a0+i][a])-vload(R)-c*.5*p.s;d-=p.s*vround(d*is);for(int k=0;k<3;k++)t[a][k]=V(0);
        for(int m=-1;m<=1;m++){vd r=d+m*p.s,e=vexp(r*r*(-al));t[a][0]+=e;if(jet){t[a][1]+=-2*al*r*e;t[a][2]+=(4*al*al*r*r-2*al)*e;}}}
      v+=t[0][0]*t[1][0]*t[2][0];if(jet){g[0]+=t[0][1]*t[1][0]*t[2][0];g[1]+=t[0][0]*t[1][1]*t[2][0];g[2]+=t[0][0]*t[1][0]*t[2][1];h[0]+=t[0][2]*t[1][0]*t[2][0];h[1]+=t[0][0]*t[1][2]*t[2][0];h[2]+=t[0][0]*t[1][0]*t[2][2];
        h[3]+=t[0][1]*t[1][1]*t[2][0];h[4]+=t[0][1]*t[1][0]*t[2][1];h[5]+=t[0][0]*t[1][1]*t[2][1];}}
    vstore(A+i*M+j0,v);if(jet){for(int a=0;a<3;a++)vstore(d1[a]+i*M+j0,g[a]);for(int a=0;a<6;a++)vstore(d2[a]+i*M+j0,h[a]);}}
  double sg;if constexpr(!jet){out+=lu_inv<M>(A,B,n,sg,false);sign*=sg;}
  else{out.v+=lu_inv<M>(A,T,n,sg,true);sign*=sg;for(int i=0;i<n;i++)for(int j=0;j<n;j++)B[j*M+i]=T[i*M+j];
    auto dt=[&](const double*u,const double*w){double t=0;_Pragma("omp simd reduction(+:t)") for(int k=0;k<n;k++)t+=u[k]*w[k];return t;};
    for(int a=0;a<3;a++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)F[a][i*M+j]=dt(d1[a]+i*M,B+j*M);
    for(int i=0;i<n;i++)for(int a=0;a<3;a++){double G=F[a][i*M+i];const J&Y=y[a0+i][a];out.l+=G*Y.l;LP out.g[q]+=G*Y.g[q];}
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double W[3][3];for(int a=0;a<3;a++)for(int b=0;b<3;b++)W[a][b]=dot(y[a0+i][a].g,y[a0+j][b].g);double t=0;for(int a=0;a<3;a++)for(int b=0;b<3;b++)t-=F[a][i*M+j]*F[b][j*M+i]*W[a][b];out.l+=(i==j?1:2)*t;
      if(i==j){const double*b=B+i*M;out.l+=W[0][0]*dt(d2[0]+i*M,b)+W[1][1]*dt(d2[1]+i*M,b)+W[2][2]*dt(d2[2]+i*M,b)+2*(W[0][1]*dt(d2[3]+i*M,b)+W[0][2]*dt(d2[4]+i*M,b)+W[1][2]*dt(d2[5]+i*M,b));}}}}
template<class S> IN void one(S&o,const double*g,const double*c,const double*s,const double*sgn,double cf){ // cf*(|sum_j e_j exp(i g.r_j)|^2-n)
  double G2=g[0]*g[0]+g[1]*g[1]+g[2]*g[2],C=0,Z=0;for(int j=0;j<N;j++){C+=sgn[j]*c[j];Z+=sgn[j]*s[j];}double v=cf*(C*C+Z*Z-N);
  if constexpr(std::is_same_v<S,double>)o+=v;else{o.v+=v;o.l+=cf*(-2*G2*(C*C+Z*Z)+2*N*G2);for(int j=0;j<N;j++){double q=2*cf*sgn[j]*(-C*s[j]+Z*c[j]);for(int a=0;a<3;a++)o.g[a*NP+j]+=q*g[a];}}}
template<class Q,class S> void eval(const double*x,S&out,double&sign){const Par&p=par;static thread_local AL double X[3][NP];static double one1[NP],spn[NP];
  for(int j=0;j<NP;j++){one1[j]=1;spn[j]=j<NUP?1:-1;}for(int i=0;i<N;i++)for(int a=0;a<3;a++)X[a][i]=x[3*i+a];for(int i=N;i<NP;i++)for(int a=0;a<3;a++)X[a][i]=0;
  static thread_local S y[N][DIM];S s0;zero(s0);sign=1;constexpr bool jet=!std::is_same_v<S,double>;
  {static thread_local AL double c[NP],s[NP];for(int g=0;g<p.nG+p.nK;g++){const double*G=g<p.nG?p.G[g]:p.K[g-p.nG];for(int j=0;j<NP;j+=8){vd ph=vload(X[0]+j)*G[0]+vload(X[1]+j)*G[1]+vload(X[2]+j)*G[2];vstore(c+j,vcos(ph));vstore(s+j,vsin(ph));}
      if(g<p.nG){one(s0,G,c,s,one1,p.pG[g]);if(p.qG[g]!=0)one(s0,G,c,s,spn,p.qG[g]);}
      else{double w=p.wK[g-p.nG],C=0;for(int j=0;j<N;j++)C+=c[j];if constexpr(!jet)s0+=w*C;else{s0.v+=w*C;s0.l-=w*C*(G[0]*G[0]+G[1]*G[1]+G[2]*G[2]);for(int a=0;a<3;a++)for(int j=0;j<N;j++)s0.g[a*NP+j]-=w*G[a]*s[j];}}}}
  constexpr int NZ=72;static thread_local S Z[NZ];static const double iL2=0;(void)iL2;
  for(int i=0;i<N;i++){for(int a=0;a<3;a++){zero(y[i][a]);if constexpr(!jet)y[i][a]=X[a][i];else{y[i][a].v=X[a][i];y[i][a].g[a*NP+i]=1;}}
    if(p.three)for(auto&z:Z)zero(z);
    for(int jv=0;jv<NV;jv++){int j0=8*jv;__mmask8 off=0,same=0;for(int q=0;q<8;q++){int j=j0+q;if(j<N&&j!=i){off|=1<<q;if((j<NUP)==(i<NUP))same|=1<<q;}}if(!off)continue;__mmask8 anti=off&~same;
      vd d[3];for(int a=0;a<3;a++)d[a]=X[a][i]-vload(X[a]+j0);mini(d);for(int a=0;a<3;a++)d[a]=sel(off,d[a],V(p.Lc));vd rr=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];__mmask8 in=lt(rr,V(p.Lc*p.Lc))&off;if(!in)continue;
      Q dX[3],zz;cst(zz,0);for(int a=0;a<3;a++)var(dX[a],d[a],a);Q r2=dX[0]*dX[0]+dX[1]*dX[1]+dX[2]*dX[2],r=Sqrt(r2);
      Q t=r-V(p.Lc);Q c3=sel(in,t*t*t,zz);Q pr=sel(same,polyc(r,c3,p.u[0],p.nu),sel(anti,polyc(r,c3,p.u[1],p.nu),zz));Q e=sel(same,polyc(r,c3,p.eta[0],p.neta),sel(anti,polyc(r,c3,p.eta[1],p.neta),zz));
      for(int a=0;a<3;a++)acc(y[i][a],i,jv,e*dX[a]);
      if(p.three){double iL=1/p.Lc;Q u2=r2*(iL*iL);Q dm=1.-Exp(r2*(-.5/(p.r0*p.r0)));Q o=1.-u2;Q cut=sel(in,dm*dm*(o*o*o),zz);Q ux=dX[0]*iL,uy=dX[1]*iL,uz=dX[2]*iL;
        static const double L1[5][3]={{0,0,0},{1,0,0},{1.5,-.5,0},{2.5,-1.5,0},{4.375,-3.75,.375}};static const int EP[5][3]={{0,0,0},{1,0,0},{2,0,0},{3,1,0},{4,2,0}},NT[5]={0,1,2,2,3};
        Q zp[5],rp[3],cm[5],sm[5];cst(zp[0],1);cst(rp[0],1);cst(cm[0],1);cst(sm[0],0);for(int k=1;k<5;k++){zp[k]=zp[k-1]*uz;cm[k]=ux*cm[k-1]-uy*sm[k-1];sm[k]=uy*cm[k-1]+ux*sm[k-1];}rp[1]=u2;rp[2]=u2*u2;
        Q H[24];int nh=0;static const double fc[9]={1,1,2,6,24,120,720,5040,40320};
        for(int l=1;l<=4;l++)for(int m=0;m<=l;m++){Q q=zz;for(int k=0;k<NT[l];k++){int pw=EP[l][k];if(pw<m)continue;double c=L1[l][k]*fc[pw]/fc[pw-m];q=q+zp[pw-m]*rp[(l-m-(pw-m))/2]*c;}
          if(!m)H[nh++]=q;else{double nn=sqrt(2*fc[l-m]/fc[l+m]);H[nh++]=q*cm[m]*nn;H[nh++]=q*sm[m]*nn;}}
        for(int w=0;w<3;w++){double iw=1/(p.wf[w]*p.Lc);Q g=Exp(r2*(-.5*iw*iw))*cut;double sc=1;int h=0;Q g2=g*g,rl=u2*(1/(p.wf[w]*p.wf[w])),rq;cst(rq,1);for(int l=1;l<=4;l++){sc/=p.wf[w];rq=rq*rl;for(int m=0;m<2*l+1;m++,h++)acc(Z[24*w+h],i,jv,g*H[h]*sc);pr=pr+g2*rq*(-2*p.cq[w][l]);}}}
      if constexpr(!jet)s0+=.5*hsum(pr);else{s0.v+=.5*hsum(pr.v);s0.l+=hsum(pr.l);for(int a=0;a<3;a++)s0.g[a*NP+i]+=hsum(pr.g[a]);}}
    if(p.three)for(int w=0;w<3;w++){int h=0;for(int l=1;l<=4;l++)for(int m=0;m<2*l+1;m++,h++)addmul(s0,p.cq[w][l],Z[24*w+h],Z[24*w+h]);}}
  out=s0;
  if(p.gauss){gdet<S>(0,0,NUP,y,out,sign);if constexpr(NDN>0)gdet<S>(1,NUP,NDN,y,out,sign);}
  else{pwdet<MM>(kvf,(NUP-1)/2,0,NUP,y,out,sign);if constexpr(NDN>0)pwdet<MM>(kvf,(NDN-1)/2,NUP,NDN,y,out,sign);}}
static void kvinit(){for(int i=0;i<par.nk;i++)for(int a=0;a<3;a++)kvf[3*i+a]=par.k[i][a];}
#include "drive.hpp"
