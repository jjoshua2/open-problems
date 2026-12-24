// Fast CPU kernels: 3D electron gas, any spin polarization, simple cubic or fcc cell, Gamma point.
// log|psi| = sum_{i<j} u_s(r) + sum_shell (pc |rho_G|^2 + ps |sigma_G|^2) + sum_i cap tanh(sum_cd T_cd V_ic.V_id / cap) + log|det_up(y)| + log|det_dn(y)|
// y_i = r_i + sum_j eta_s(r_ij) d_ij,  V_ic = sum_j g_c(r_ij) d_ij, s = same/opposite spin. Radial functions are (x-1)^3 x^k, x = r/Lc < 1.
#include <cmath>
#include <cstring>
#include <vector>
#include <random>
#include <algorithm>
#include <omp.h>
#include <immintrin.h>
typedef int64_t I; typedef std::vector<double> V;
#define BL(n) scipy_##n##_64_
extern "C" {
void BL(dgemm)(const char*,const char*,const I*,const I*,const I*,const double*,const double*,const I*,const double*,const I*,const double*,double*,const I*);
void BL(dsyrk)(const char*,const char*,const I*,const I*,const double*,const double*,const I*,const double*,double*,const I*);
void BL(dgetrf)(const I*,const I*,double*,const I*,I*,I*);
void BL(dgetri)(const I*,double*,const I*,const I*,double*,const I*,I*);
void scipy_openblas_set_num_threads64_(int);
}
static const int KU=9,KE=8,NB=4,NC=8,NT=36;
struct Sys{int n,m,ms[2],off[2],S,nG,nks[2],type; double A[9],Ai[9],ac,Lc,cu[2][KU],ce[2][KE],pc[32],ps[32],T[NC][NC]; double cap=2; bool tri; std::vector<double> G,k[2]; std::vector<int> sh; double kap,vc; int mm; std::vector<int> ex,ey,ez0,ez1; V ew; };
static Sys S;
extern "C" int nfeat(){return 2*KU+2*S.S+NT+2*KE;}

// cell rows A (bohr); type 0 simple cubic side ac, 1 fcc with cubic side ac
static inline void wrap3(double*r){double f[3];for(int a=0;a<3;a++){f[a]=r[0]*S.Ai[a]+r[1]*S.Ai[3+a]+r[2]*S.Ai[6+a];f[a]=std::floor(f[a]);}for(int a=0;a<3;a++)r[a]-=f[0]*S.A[a]+f[1]*S.A[3+a]+f[2]*S.A[6+a];}
extern "C" void setup(int nu,int nd,const double*A,const double*Ai,int type,double ac,double Lc,int ns,int nG,const double*G,const int*sh,int nku,const double*ku,int nkd,const double*kd,double kap){
  scipy_openblas_set_num_threads64_(1);int n=nu+nd;S.n=n;S.m=nu;S.ms[0]=nu;S.ms[1]=nd;S.off[0]=0;S.off[1]=nu;memcpy(S.A,A,72);memcpy(S.Ai,Ai,72);S.type=type;S.ac=ac;S.Lc=Lc;S.S=ns;S.nG=nG;S.nks[0]=nku;S.nks[1]=nkd;S.G.assign(G,G+3*nG);S.sh.assign(sh,sh+nG);S.k[0].assign(ku,ku+3*nku);S.k[1].assign(kd,kd+3*nkd);
  S.kap=kap;double om=std::fabs(A[0]*(A[4]*A[8]-A[5]*A[7])-A[1]*(A[3]*A[8]-A[5]*A[6])+A[2]*(A[3]*A[7]-A[4]*A[6]));double cut=4*kap*kap*29.,tot=0;S.ex.clear();S.ey.clear();S.ez0.clear();S.ez1.clear();S.ew.clear();int mm=0;
  double B[9];for(int a=0;a<3;a++)for(int c=0;c<3;c++)B[3*a+c]=2*M_PI*Ai[3*c+a]; // rows b_a = 2 pi (A^-1)^T
  for(int a=0;a<3;a++){double l=std::sqrt(A[3*a]*A[3*a]+A[3*a+1]*A[3*a+1]+A[3*a+2]*A[3*a+2]);mm=std::max(mm,(int)(std::sqrt(cut)*l/(2*M_PI))+1);}
  auto g2=[&](int a,int b,int z){double q=0;for(int c=0;c<3;c++){double v=a*B[c]+b*B[3+c]+z*B[6+c];q+=v*v;}return q;};
  int used=0;for(int a=0;a<=mm;a++)for(int b=-mm;b<=mm;b++){int z0=1e6,z1=-1e6;for(int z=-mm;z<=mm;z++){if(!(a>0||(a==0&&b>0)||(a==0&&b==0&&z>0)))continue;if(g2(a,b,z)>cut)continue;z0=std::min(z0,z);z1=std::max(z1,z);}
    if(z1<z0)continue;S.ex.push_back(a);S.ey.push_back(b);S.ez0.push_back(z0);S.ez1.push_back(z1);for(int z=z0;z<=z1;z++){double q=g2(a,b,z),w=2*(4*M_PI/om)*std::exp(-q/(4*kap*kap))/q;S.ew.push_back(w);tot+=w;used=std::max(used,std::max(std::abs(b),std::max(a,std::abs(z))));}}
  S.mm=used;double bg=M_PI/(kap*kap*om);
  double xi=tot-2*kap/std::sqrt(M_PI)-bg;for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int z=-3;z<=3;z++){double r=0;for(int c=0;c<3;c++){double v=a*A[c]+b*A[3+c]+z*A[6+c];r+=v*v;}r=std::sqrt(r);if(r>0)xi+=std::erfc(kap*r)/r;}
  S.vc=-.5*n*(n-1)*bg+.5*n*xi-.5*n*tot;}
extern "C" void setcap(double c){S.cap=c;}
extern "C" void setpar(const double*cu,const double*ce,const double*pc,const double*ps,const double*T){memcpy(S.cu,cu,sizeof S.cu);memcpy(S.ce,ce,sizeof S.ce);memcpy(S.pc,pc,8*S.S);memcpy(S.ps,ps,8*S.S);memcpy(S.T,T,sizeof S.T);S.tri=false;for(int i=0;i<64;i++)if(T[i]!=0)S.tri=true;}

struct W{ int n; V w3,f1,f2,U,dx,dy,dz,x, X[3],Y[3],Gd[3],Vc,Wc, ph[2],D[2][3],inv[2],J,K,B[3],work,co,si; std::vector<I> pv;
  W(){n=S.n;int m=std::max(S.ms[0],S.ms[1]);for(V*p:{&dx,&dy,&dz,&x})p->resize(n*n);for(auto&v:X)v.resize(n);for(auto&v:Y)v.resize(n);for(auto&v:Gd)v.resize(n);Vc.resize(NC*3*n);Wc.resize(NC*3*n);U.resize(NC*3*n);w3.resize(n);f1.resize(n);f2.resize(n);for(int s=0;s<2;s++){ph[s].resize(m*m);inv[s].resize(m*m);for(auto&v:D[s])v.resize(m*m);}for(auto&v:B)v.resize(m*m);work.resize(64*m);pv.resize(m);co.resize(n);si.resize(n);}};
static inline void hor(const double*c,int K,double x,double&f,double&f1){double v=0,d=0;for(int k=K-1;k>=0;k--){d=d*x+v;v=v*x+c[k];}double q=x-1,q2=q*q;f=q2*q*v;f1=q2*(3*v+q*d);}
static inline void hor2(const double*c,int K,double x,double&f,double&f1,double&f2){double v=0,d=0,s=0;for(int k=K-1;k>=0;k--){s=s*x+2*d;d=d*x+v;v=v*x+c[k];}double q=x-1,q2=q*q;f=q2*q*v;f1=q2*(3*v+q*d);f2=q*(6*v+6*q*d+q2*s);}

// log|psi| and gradient; leaves y, inverses, G, V in w. det=false skips nothing (kept simple)
static double core(const double*R,double*g,W&w,bool gr=true){
  const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5*L;const bool fcc=S.type==1;double lg=0;
  double*X=w.X[0].data(),*Y=w.X[1].data(),*Z=w.X[2].data();for(int i=0;i<n;i++){X[i]=R[3*i];Y[i]=R[3*i+1];Z[i]=R[3*i+2];}
  memset(g,0,24*n);double u2=0;const bool tri=S.tri;if(tri)memset(w.Vc.data(),0,8*w.Vc.size());
  for(int i=0;i<n;i++){double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];const double xi=X[i],yi=Y[i],zi=Z[i];
    if(fcc)
    #pragma omp simd
    for(int j=0;j<n;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);double u=std::fabs(a),v=std::fabs(b),w_=std::fabs(c),mn=std::min(u,std::min(v,w_));double on=(u+v+w_-mn>hf)?hf:0.;a-=std::copysign(u>mn?on:0.,a);b-=std::copysign(v>mn?on:0.,b);c-=std::copysign(w_>mn?on:0.,c);dx[j]=a;dy[j]=b;dz[j]=c;xx[j]=std::sqrt(a*a+b*b+c*c)*iLc;}
    else for(int j=0;j<n;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);dx[j]=a;dy[j]=b;dz[j]=c;xx[j]=std::sqrt(a*a+b*b+c*c)*iLc;}
    xx[i]=2;double gx=0,gy=0,gz=0,bx=0,by=0,bz=0;
    for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];const double*cu=S.cu[s],*ce=S.ce[s];
      #pragma omp simd reduction(+:u2,gx,gy,gz,bx,by,bz)
      for(int j=j0;j<j0+mc;j++){double x=xx[j],on=x<1?1.:0.,xq=x<1?x:1.,u,u1,e,e1;hor(cu,KU,xq,u,u1);hor(ce,KE,xq,e,e1);u2+=u;double q=on*u1/(xq*Lc*Lc);gx+=q*dx[j];gy+=q*dy[j];gz+=q*dz[j];bx+=e*dx[j];by+=e*dy[j];bz+=e*dz[j];}
      if(tri){double a0=0,b0=0,c0=0,a1=0,b1=0,c1=0,a2=0,b2=0,c2=0,a3=0,b3=0,c3=0;
        #pragma omp simd reduction(+:a0,b0,c0,a1,b1,c1,a2,b2,c2,a3,b3,c3)
        for(int j=j0;j<j0+mc;j++){double x=xx[j],q=x<1?x-1:0.,f0=q*q*q,f1=f0*x,f2=f1*x,f3=f2*x,X_=dx[j],Y_=dy[j],Z_=dz[j];a0+=f0*X_;b0+=f0*Y_;c0+=f0*Z_;a1+=f1*X_;b1+=f1*Y_;c1+=f1*Z_;a2+=f2*X_;b2+=f2*Y_;c2+=f2*Z_;a3+=f3*X_;b3+=f3*Y_;c3+=f3*Z_;}
        double*v=&w.Vc[NB*s*3*n];v[0*n+i]=a0;v[1*n+i]=b0;v[2*n+i]=c0;v[3*n+i]=a1;v[4*n+i]=b1;v[5*n+i]=c1;v[6*n+i]=a2;v[7*n+i]=b2;v[8*n+i]=c2;v[9*n+i]=a3;v[10*n+i]=b3;v[11*n+i]=c3;}}
    g[3*i]=gx;g[3*i+1]=gy;g[3*i+2]=gz;w.Y[0][i]=X[i]+bx;w.Y[1][i]=Y[i]+by;w.Y[2][i]=Z[i]+bz;}
  lg+=.5*u2;
  // plane waves
  for(int k=0;k<S.nG;k++){double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2],pc=S.pc[S.sh[k]],ps=S.ps[S.sh[k]];if(pc==0&&ps==0)continue;double*c=w.co.data(),*s=w.si.data();double C[2]={0,0},Q[2]={0,0};
    #pragma omp simd
    for(int i=0;i<n;i++){double p=kx*X[i]+ky*Y[i]+kz*Z[i];c[i]=std::cos(p);s[i]=std::sin(p);}
    for(int i=0;i<n;i++){C[i>=m]+=c[i];Q[i>=m]+=s[i];}
    double Ct=C[0]+C[1],Qt=Q[0]+Q[1],Cs=C[0]-C[1],Qs=Q[0]-Q[1];lg+=pc*(Ct*Ct+Qt*Qt-n)+ps*(Cs*Cs+Qs*Qs-n);
    for(int i=0;i<n;i++){double z=i<m?1:-1,f=2*pc*(-Ct*s[i]+Qt*c[i])+2*ps*z*(-Cs*s[i]+Qs*c[i]);g[3*i]+=f*kx;g[3*i+1]+=f*ky;g[3*i+2]+=f*kz;}}
  // determinants: ph[a + m*i]
  for(int s=0;s<2;s++){const int m=S.ms[s],of=S.off[s];if(!m)continue;I M=m,info,lw=64*m;double*P=w.ph[s].data();const int nk=S.nks[s];
    for(int i=0;i<m;i++){double*p=P+(size_t)m*i,*d0=&w.D[s][0][(size_t)m*i],*d1=&w.D[s][1][(size_t)m*i],*d2=&w.D[s][2][(size_t)m*i];double yx=w.Y[0][of+i],yy=w.Y[1][of+i],yz=w.Y[2][of+i];p[0]=1;d0[0]=d1[0]=d2[0]=0;const double*k=S.k[s].data();
      #pragma omp simd
      for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz,c=std::cos(f),q=std::sin(f);p[1+a]=c;p[1+nk+a]=q;d0[1+a]=-k[3*a]*q;d1[1+a]=-k[3*a+1]*q;d2[1+a]=-k[3*a+2]*q;d0[1+nk+a]=k[3*a]*c;d1[1+nk+a]=k[3*a+1]*c;d2[1+nk+a]=k[3*a+2]*c;}}
    double*A=w.inv[s].data();memcpy(A,P,8*m*m);BL(dgetrf)(&M,&M,A,&M,w.pv.data(),&info);for(int i=0;i<m;i++)lg+=std::log(std::fabs(A[i+m*i]));if(!gr)continue;BL(dgetri)(&M,A,&M,w.pv.data(),w.work.data(),&lw,&info); // inv[i + m*a]
    for(int c=0;c<3;c++)for(int i=0;i<m;i++){double q=0;const double*d=&w.D[s][c][(size_t)m*i];
      #pragma omp simd reduction(+:q)
      for(int a=0;a<m;a++)q+=d[a]*A[i+(size_t)m*a];
      w.Gd[c][of+i]=q;}}
  // three-body value and adjoint
  if(tri){double f=0;std::fill(w.w3.begin(),w.w3.end(),0.);for(int c=0;c<NC;c++){double*o=&w.U[c*3*n];memset(o,0,24*n);for(int d=0;d<NC;d++){double t=S.T[c][d];if(t==0)continue;const double*v=&w.Vc[d*3*n];for(int i=0;i<3*n;i++)o[i]+=2*t*v[i];}const double*v=&w.Vc[c*3*n];for(int a=0;a<3;a++)for(int i=0;i<n;i++)w.w3[i]+=.5*o[a*n+i]*v[a*n+i];}
    for(int i=0;i<n;i++){double t=std::tanh(w.w3[i]/S.cap);f+=S.cap*t;w.f1[i]=1-t*t;w.f2[i]=-2*t*(1-t*t)/S.cap;}
    for(int c=0;c<3*NC;c++){const double*u=&w.U[c*n];double*o=&w.Wc[c*n];for(int i=0;i<n;i++)o[i]=u[i]*w.f1[i];}lg+=f;}
  if(!gr)return lg;
  // back-propagation through pairs
  const double*Gx=w.Gd[0].data(),*Gy=w.Gd[1].data(),*Gz=w.Gd[2].data();
  for(int i=0;i<n;i++){const double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];double gx=Gx[i],gy=Gy[i],gz=Gz[i];
    for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];const double*ce=S.ce[s];const double ax=Gx[i],ay=Gy[i],az=Gz[i];
      #pragma omp simd reduction(+:gx,gy,gz)
      for(int j=j0;j<j0+mc;j++){double x=xx[j],on=x<1?1.:0.,xq=x<1?x:1.,e,e1;hor(ce,KE,xq,e,e1);double a=ax-Gx[j],b=ay-Gy[j],c=az-Gz[j],q=on*e1/(xq*Lc*Lc)*(a*dx[j]+b*dy[j]+c*dz[j]);gx+=e*a+q*dx[j];gy+=e*b+q*dy[j];gz+=e*c+q*dz[j];}
      if(tri){const double*w0=&w.Wc[NB*s*3*n];const double*p00=w0+0*n,q00=p00[i];const double*p01=w0+1*n,q01=p01[i];const double*p02=w0+2*n,q02=p02[i];const double*p10=w0+3*n,q10=p10[i];const double*p11=w0+4*n,q11=p11[i];const double*p12=w0+5*n,q12=p12[i];const double*p20=w0+6*n,q20=p20[i];const double*p21=w0+7*n,q21=p21[i];const double*p22=w0+8*n,q22=p22[i];const double*p30=w0+9*n,q30=p30[i];const double*p31=w0+10*n,q31=p31[i];const double*p32=w0+11*n,q32=p32[i];
        #pragma omp simd reduction(+:gx,gy,gz)
        for(int j=j0;j<j0+mc;j++){double x=xx[j],q=x<1?x-1:0.,xq=x<1?x:1.,ix=1/xq,X_=dx[j],Y_=dy[j],Z_=dz[j],q2=q*q,z=0,sx=0,sy=0,sz=0,e,a,b,c,xk=1;a=q00-p00[j];b=q01-p01[j];c=q02-p02[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+0*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q10-p10[j];b=q11-p11[j];c=q12-p12[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+1*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q20-p20[j];b=q21-p21[j];c=q22-p22[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+2*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q30-p30[j];b=q31-p31[j];c=q32-p32[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+3*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;z*=ix/(Lc*Lc);gx+=sx+z*X_;gy+=sy+z*Y_;gz+=sz+z*Z_;}}}
    g[3*i]+=gx;g[3*i+1]+=gy;g[3*i+2]+=gz;}
  return lg;}

static double potential(const double*R,W&w){const int n=S.n,m2=S.mm;const double kL=S.kap*S.Lc;double v=S.vc,e=0;
  for(int i=0;i<n;i++){const double*xx=&w.x[(size_t)i*n];
    for(int j=0;j<i;j++){double r=xx[j]*S.Lc;e+=std::erfc(S.kap*r)/r;}}
  v+=e;static thread_local V t[3][2];int st=2*m2+1;for(int a=0;a<3;a++){for(int q=0;q<2;q++)t[a][q].resize(st*n);for(int i=0;i<n;i++){double fr=2*M_PI*(R[3*i]*S.Ai[a]+R[3*i+1]*S.Ai[3+a]+R[3*i+2]*S.Ai[6+a]),cc=std::cos(fr),ss=std::sin(fr),p=1,q=0;for(int k=0;k<=m2;k++){t[a][0][(m2+k)*n+i]=t[a][0][(m2-k)*n+i]=p;t[a][1][(m2+k)*n+i]=q;t[a][1][(m2-k)*n+i]=-q;double z=p*cc-q*ss;q=p*ss+q*cc;p=z;}}}
  V pc(n),ps(n);const double*W_=S.ew.data();double rs=0;
  for(size_t l=0;l<S.ex.size();l++){const double*a0=&t[0][0][(m2+S.ex[l])*n],*a1=&t[0][1][(m2+S.ex[l])*n],*b0=&t[1][0][(m2+S.ey[l])*n],*b1=&t[1][1][(m2+S.ey[l])*n];double*p=pc.data(),*q=ps.data();
    #pragma omp simd
    for(int i=0;i<n;i++){p[i]=a0[i]*b0[i]-a1[i]*b1[i];q[i]=a0[i]*b1[i]+a1[i]*b0[i];}
    for(int z=S.ez0[l];z<=S.ez1[l];z++){const double*c0=&t[2][0][(m2+z)*n],*c1=&t[2][1][(m2+z)*n];double C=0,Q=0;
      #pragma omp simd reduction(+:C,Q)
      for(int i=0;i<n;i++){C+=p[i]*c0[i]-q[i]*c1[i];Q+=p[i]*c1[i]+q[i]*c0[i];}
      rs+=*W_++*(C*C+Q*Q);}}
  return v+.5*rs;}

// out: E parts [V, lap log|psi|, |grad|^2], features
static void full(const double*R,double*out,double*F,W&w,double*g){
  const int n=S.n,m=S.m,N3=3*n;const double Lc=S.Lc,iL2=1/(Lc*Lc);double lg=core(R,g,w);out[3]=lg;out[0]=potential(R,w);double gg=0;for(int i=0;i<N3;i++)gg+=g[i]*g[i];out[2]=gg;double lap=0;
  double*Fu=F,*Fp=F+2*KU,*Ft=Fp+2*S.S,*Fe=Ft+NT;memset(F,0,8*nfeat());
  const double*Gx=w.Gd[0].data(),*Gy=w.Gd[1].data(),*Gz=w.Gd[2].data();
  w.J.resize((size_t)N3*N3);double*J=w.J.data(); // J[k-coord + N3*(i-coord)] = d y_i / d r_k
  const bool tri=S.tri;
  for(int i=0;i<n;i++){const double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];double sm[6]={1,0,0,1,0,1},ly[3]={0,0,0};double*j0p=J+(size_t)N3*3*i,*j1p=j0p+N3,*j2p=j1p+N3;
    double SM[NC][6],LV[NC][3];memset(SM,0,sizeof SM);memset(LV,0,sizeof LV);double MM[2][NB][NB];memset(MM,0,sizeof MM);double gs[3]={0,0,0},g2s=0;
    for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];
      for(int j=j0;j<j0+mc;j++){double x=xx[j];if(x>=1){for(int a=0;a<3;a++)j0p[3*j+a]=j1p[3*j+a]=j2p[3*j+a]=0;continue;}
        double u,u1,u2,e,e1,e2,ix=1/x;hor2(S.cu[s],KU,x,u,u1,u2);hor2(S.ce[s],KE,x,e,e1,e2);lap+=(u2+2*u1*ix)*iL2;
        double q3=(x-1)*(x-1)*(x-1),xp=1;for(int k=0;k<KU;k++){Fu[s*KU+k]+=.5*q3*xp;xp*=x;}
        double a=dx[j],b=dy[j],c=dz[j],pr=.5*((Gx[i]-Gx[j])*a+(Gy[i]-Gy[j])*b+(Gz[i]-Gz[j])*c);xp=1;for(int k=0;k<KE;k++){Fe[s*KE+k]+=pr*q3*xp;xp*=x;}
        double q=e1*ix*iL2,M[6]={e+q*a*a,q*a*b,q*a*c,e+q*b*b,q*b*c,e+q*c*c};for(int l=0;l<6;l++)sm[l]+=M[l];
        j0p[3*j]=-M[0];j0p[3*j+1]=j1p[3*j]=-M[1];j0p[3*j+2]=j2p[3*j]=-M[2];j1p[3*j+1]=-M[3];j1p[3*j+2]=j2p[3*j+1]=-M[4];j2p[3*j+2]=-M[5];
        double z=2*(e2+4*e1*ix)*iL2;ly[0]+=z*a;ly[1]+=z*b;ly[2]+=z*c;
        if(tri){double gv[NB],g1[NB],g2;xp=1;double q0=x-1;for(int k=0;k<NB;k++){gv[k]=q0*q0*q0*xp;double xk1=k?xp*ix:0,xk2=k>1?xk1*ix:0;g1[k]=3*q0*q0*xp+k*q0*q0*q0*xk1;g2=6*q0*xp+6*k*q0*q0*xk1+k*(k-1)*q0*q0*q0*xk2;xp*=x;
            double t=g1[k]*ix*iL2,*sk=SM[k+NB*s];sk[0]+=gv[k]+t*a*a;sk[1]+=t*a*b;sk[2]+=t*a*c;sk[3]+=gv[k]+t*b*b;sk[4]+=t*b*c;sk[5]+=gv[k]+t*c*c;double y=2*(g2+4*g1[k]*ix)*iL2;double*lv=LV[k+NB*s];lv[0]+=y*a;lv[1]+=y*b;lv[2]+=y*c;}
          {double h[3]={0,0,0},z_=0;for(int k=0;k<NB;k++){const double*u_=&w.U[(k+NB*s)*3*n];double ux=u_[i],uy=u_[n+i],uz=u_[2*n+i];h[0]+=gv[k]*ux;h[1]+=gv[k]*uy;h[2]+=gv[k]*uz;z_+=g1[k]*ix*iL2*(ux*a+uy*b+uz*c);}h[0]+=z_*a;h[1]+=z_*b;h[2]+=z_*c;for(int l=0;l<3;l++){gs[l]+=h[l];g2s+=h[l]*h[l];}}
          for(int k=0;k<NB;k++)for(int l=k;l<NB;l++)MM[s][k][l]+=3*gv[k]*gv[l]+x*(gv[k]*g1[l]+gv[l]*g1[k])+x*x*g1[k]*g1[l];}
      }}
    j0p[3*i]=sm[0];j0p[3*i+1]=j1p[3*i]=sm[1];j0p[3*i+2]=j2p[3*i]=sm[2];j1p[3*i+1]=sm[3];j1p[3*i+2]=j2p[3*i+1]=sm[4];j2p[3*i+2]=sm[5];
    lap+=Gx[i]*ly[0]+Gy[i]*ly[1]+Gz[i]*ly[2];
    if(tri)for(int c=0;c<NC;c++)for(int d=c;d<NC;d++){double t=S.T[c][d]*(c==d?1:2);if(t==0)continue;double q=0;for(int a=0;a<3;a++)q+=w.Vc[(c*3+a)*n+i]*LV[d][a]+w.Vc[(d*3+a)*n+i]*LV[c][a];const double*A=SM[c],*B=SM[d];q+=2*(A[0]*B[0]+A[3]*B[3]+A[5]*B[5]+2*(A[1]*B[1]+A[2]*B[2]+A[4]*B[4]));if(c/NB==d/NB)q+=2*MM[c/NB][c%NB][d%NB];lap+=t*q*w.f1[i];}
    if(tri)lap+=w.f2[i]*(g2s+gs[0]*gs[0]+gs[1]*gs[1]+gs[2]*gs[2]);
  }
  {if(!tri){ // V needed for the features even when T = 0
      for(int i=0;i<n;i++)for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];for(int k=0;k<NB;k++){double a=0,b=0,c=0;const double*xx=&w.x[(size_t)i*n],*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n];
        #pragma omp simd reduction(+:a,b,c)
        for(int j=j0;j<j0+mc;j++){double x=xx[j],q=x<1?x-1:0.,f=q*q*q;for(int l=0;l<k;l++)f*=x;a+=f*dx[j];b+=f*dy[j];c+=f*dz[j];}
        double*v=&w.Vc[(k+NB*s)*3*n];v[i]=a;v[i+n]=b;v[i+2*n]=c;}}}
    int t=0;for(int c=0;c<NC;c++)for(int d=c;d<NC;d++,t++){double q=0;const double*a=&w.Vc[c*3*n],*b=&w.Vc[d*3*n];for(int l=0;l<3;l++)for(int i=0;i<n;i++)q+=a[l*n+i]*b[l*n+i]*(tri?w.f1[i]:1.);Ft[t]=q*(c==d?1:2);}}
  for(int k=0;k<S.nG;k++){double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2],k2=kx*kx+ky*ky+kz*kz,C[2]={0,0},Q[2]={0,0};for(int i=0;i<n;i++){double p=kx*w.X[0][i]+ky*w.X[1][i]+kz*w.X[2][i];C[i>=m]+=std::cos(p);Q[i>=m]+=std::sin(p);}
    double a=(C[0]+C[1])*(C[0]+C[1])+(Q[0]+Q[1])*(Q[0]+Q[1])-n,b=(C[0]-C[1])*(C[0]-C[1])+(Q[0]-Q[1])*(Q[0]-Q[1])-n;int s=S.sh[k];Fp[s]+=a;Fp[S.S+s]+=b;lap-=2*k2*(S.pc[s]*a+S.ps[s]*b);}
  // determinant curvature
  double one=1,zero=0;
  for(int s=0;s<2;s++){const int m=S.ms[s],m3=3*m;if(!m)continue;w.K.resize((size_t)m3*m3);I M3=m3,NN=N3,M=m;BL(dsyrk)("U","T",&M3,&NN,&one,J+(size_t)N3*3*S.off[s],&NN,&zero,w.K.data(),&M3);double*K=w.K.data();
    for(int c=0;c<3;c++)BL(dgemm)("T","T",&M,&M,&M,&one,w.D[s][c].data(),&M,w.inv[s].data(),&M,&zero,w.B[c].data(),&M); // B[c][i+m*j]=sum_a D[c][a,i] inv[j,a]
    const double*P=w.ph[s].data(),*A=w.inv[s].data();const int nk=S.nks[s];const double*kv=S.k[s].data();auto Kx=[&](int a,int b){return a<=b?K[a+(size_t)m3*b]:K[b+(size_t)m3*a];};double q=0;
    for(int i=0;i<m;i++){double k00=Kx(3*i,3*i),k01=Kx(3*i,3*i+1),k02=Kx(3*i,3*i+2),k11=Kx(3*i+1,3*i+1),k12=Kx(3*i+1,3*i+2),k22=Kx(3*i+2,3*i+2);
      for(int a=0;a<nk;a++){double x=kv[3*a],y=kv[3*a+1],z=kv[3*a+2],kk=x*x*k00+y*y*k11+z*z*k22+2*(x*y*k01+x*z*k02+y*z*k12);q-=kk*(P[1+a+(size_t)m*i]*A[i+(size_t)m*(1+a)]+P[1+nk+a+(size_t)m*i]*A[i+(size_t)m*(1+nk+a)]);}
      for(int j=0;j<=i;j++){double z=0;for(int a=0;a<3;a++)for(int b=0;b<3;b++)z+=w.B[a][i+(size_t)m*j]*w.B[b][j+(size_t)m*i]*(j==i?Kx(3*i+a,3*j+b):K[3*j+b+(size_t)m3*(3*i+a)]);q-=(i==j?1:2)*z;}}
    lap+=q;}
  out[1]=lap;}

static inline void ftz(){_mm_setcsr(_mm_getcsr()|0x8040);}
extern "C" double grad1(const double*R,double*g){static thread_local W*w=nullptr;if(!w||w->n!=S.n)w=new W();return core(R,g,*w);}
extern "C" void measure(int nw,const double*R,double*out,double*F){const int nf=nfeat();
  #pragma omp parallel
  {ftz();W w;V g(3*S.n);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++)full(R+(size_t)k*3*S.n,out+4*k,F+(size_t)k*nf,w,g.data());}}
extern "C" void hmc(int nw,double*R,double*lp,int nt,int nl,double eps,uint64_t seed,double*st){const int N=3*S.n;double acc=0;
  #pragma omp parallel reduction(+:acc)
  {ftz();W w;V x(N),p(N),g(N),g0(N);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N;double l=core(r,g0.data(),w);
    for(int t=0;t<nt;t++){double h0=2*l;for(int i=0;i<N;i++){x[i]=r[i];p[i]=nd(rng);h0-=.5*p[i]*p[i];g[i]=g0[i];}double e=eps*(.8+.4*ud(rng)),ln=l;
      for(int s=0;s<nl;s++){for(int i=0;i<N;i++){p[i]+=e*g[i];x[i]+=e*p[i];}ln=core(x.data(),g.data(),w);for(int i=0;i<N;i++)p[i]+=e*g[i];}
      double h=2*ln;for(int i=0;i<N;i++)h-=.5*p[i]*p[i];if(std::log(ud(rng))<h-h0){memcpy(r,x.data(),8*N);for(int i=0;i<N;i+=3)wrap3(r+i);g0=g;l=ln;acc+=1;}}
    lp[k]=l;}}
  st[0]=acc/(nw*(double)nt);}

// The verifier's sampler: Gaussian Metropolis with all-electron (mode 0) or one-electron (mode 1) moves, positions wrapped into the cell
// ---- value-only kernels for the verifier's Metropolis moves (same function as core, no derivatives)
#define DIST(a,b,c) if(fcc){a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);double u_=std::fabs(a),v_=std::fabs(b),w_=std::fabs(c),mn=std::min(u_,std::min(v_,w_)),on=(u_+v_+w_-mn>hf)?hf:0.;a-=std::copysign(u_>mn?on:0.,a);b-=std::copysign(v_>mn?on:0.,b);c-=std::copysign(w_>mn?on:0.,c);}else{a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);}
#define DISTF(a,b,c) if(fcc){a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);float u_=std::fabs(a),v_=std::fabs(b),w_=std::fabs(c),mn=std::min(u_,std::min(v_,w_)),on=(u_+v_+w_-mn>hf)?hf:0.f;a-=std::copysign(u_>mn?on:0.f,a);b-=std::copysign(v_>mn?on:0.f,b);c-=std::copysign(w_>mn?on:0.f,c);}else{a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);}
#define POLY9(c,x) (c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*(c[4]+x*(c[5]+x*(c[6]+x*(c[7]+x*c[8]))))))))
#define POLY8(c,x) (c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*(c[4]+x*(c[5]+x*(c[6]+x*c[7])))))))
struct F{int n;std::vector<float> Pf[2],Af,XF,YF,VF,CF;V ph;V X[3],Y,Vc,P[2],A,co,si,Gc,Gs;double u2,C[2][256],Q[2][256];std::vector<I> pv;std::vector<char> ch;
  F(){n=S.n;for(auto&v:X)v.resize(n+8);Y.resize(3*n+8);Vc.resize(NC*3*n+8);int m=std::max(S.ms[0],S.ms[1]);for(int s=0;s<2;s++){P[s].resize(S.ms[s]*S.ms[s]);Pf[s].resize(S.ms[s]*S.ms[s]);}ph.resize(m+8);Af.resize((m+32)*(m+1)+32);XF.resize(3*n+48);YF.resize(3*n+48);VF.resize(NC*3*n+48);CF.resize(2*n+48);A.resize((m+32)*(m+1)+16);pv.resize(m);co.resize(std::max(n,S.nG));si.resize(std::max(n,S.nG));ch.resize(n);}};
static inline void orb(double*p,double yx,double yy,double yz,const double*k,int nk){p[0]=1;
  #pragma omp simd
  for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz;p[1+a]=std::cos(f);p[1+nk+a]=std::sin(f);}}
// log|det| by blocked LU, matrix stored by rows (ld multiple of 16, 64-byte aligned), pivoting over rows. Whole-row swaps and the triangular solve then run on contiguous memory.
template<class T> struct VT; template<> struct VT<float>{typedef __m512 v;typedef __mmask16 k;static const int w=16;static inline v l(const float*p){return _mm512_loadu_ps(p);}static inline v lm(k m,const float*p){return _mm512_maskz_loadu_ps(m,p);}static inline void s(float*p,v a){_mm512_storeu_ps(p,a);}static inline v b(float a){return _mm512_set1_ps(a);}static inline v fn(v a,v b_,v c){return _mm512_fnmadd_ps(a,b_,c);}static inline v abs(v a){return _mm512_abs_ps(a);}static inline v mx(v a,v b_){return _mm512_max_ps(a,b_);}static inline float rm(v a){return _mm512_reduce_max_ps(a);}static inline k eq(v a,v b_){return _mm512_cmp_ps_mask(a,b_,_CMP_EQ_OQ);}};
template<> struct VT<double>{typedef __m512d v;typedef __mmask8 k;static const int w=8;static inline v l(const double*p){return _mm512_loadu_pd(p);}static inline v lm(k m,const double*p){return _mm512_maskz_loadu_pd(m,p);}static inline void s(double*p,v a){_mm512_storeu_pd(p,a);}static inline v b(double a){return _mm512_set1_pd(a);}static inline v fn(v a,v b_,v c){return _mm512_fnmadd_pd(a,b_,c);}static inline v abs(v a){return _mm512_abs_pd(a);}static inline v mx(v a,v b_){return _mm512_max_pd(a,b_);}static inline double rm(v a){return _mm512_reduce_max_pd(a);}static inline k eq(v a,v b_){return _mm512_cmp_pd_mask(a,b_,_CMP_EQ_OQ);}};
template<class T,int NBK> static double lur(T*A,int n,int ld){typedef VT<T> O;typedef typename O::v v;const int w=O::w;double lg=0,pr=1;alignas(64) static thread_local T W[NBK*640];
  for(int k=0;k<n;k+=NBK){const int b=std::min(NBK,n-k),m=n-k,mp=(m+w-1)/w*w;int pv[NBK];
    // panel copied to columns, padded with zeros
    for(int i=0;i<m;i++){const T*r=A+(size_t)ld*(k+i)+k;for(int j=0;j<b;j++)W[(size_t)mp*j+i]=r[j];}for(int j=0;j<b;j++)for(int i=m;i<mp;i++)W[(size_t)mp*j+i]=0;
    for(int j=0;j<b;j++){T*c=W+(size_t)mp*j;const int s0=j/w*w;typename O::k m0=(typename O::k)(~0u<<(j-s0));v q=O::abs(O::lm(m0,c+s0));for(int i=s0+w;i<mp;i+=w)q=O::mx(q,O::abs(O::l(c+i)));T mx=O::rm(q);int p=j;if(std::fabs(c[j])!=mx){v t=O::b(mx);unsigned h=(unsigned)(O::eq(O::abs(O::lm(m0,c+s0)),t)&m0);int i=s0;while(!h){i+=w;h=(unsigned)O::eq(O::abs(O::l(c+i)),t);}p=i+__builtin_ctz(h);}
      pv[j]=p;if(p!=j)for(int z=0;z<b;z++)std::swap(W[(size_t)mp*z+j],W[(size_t)mp*z+p]);pr*=mx;if((j&7)==7||j==b-1){lg+=std::log(pr);pr=1;}
      const T iv=1/c[j];const int s1=(j+1)/w*w;const typename O::k m1=(typename O::k)(~0u<<(j+1-s1));{const v I_=O::b(iv);
        if constexpr(w==16){_mm512_mask_storeu_ps(c+s1,m1,_mm512_mul_ps(_mm512_loadu_ps(c+s1),I_));for(int i=s1+w;i<mp;i+=w)O::s(c+i,_mm512_mul_ps(O::l(c+i),I_));}else{_mm512_mask_storeu_pd(c+s1,m1,_mm512_mul_pd(_mm512_loadu_pd(c+s1),I_));for(int i=s1+w;i<mp;i+=w)O::s(c+i,_mm512_mul_pd(O::l(c+i),I_));}}
      int z=j+1;for(;z<b;z+=4){const int e=std::min(4,b-z);v f[4];for(int y=0;y<e;y++)f[y]=O::b(W[(size_t)mp*(z+y)+j]);
        {v l0=O::lm(m1,c+s1);for(int y=0;y<e;y++){T*d=W+(size_t)mp*(z+y)+s1;O::s(d,O::fn(l0,f[y],O::l(d)));}}
        for(int i=s1+w;i<mp;i+=w){v l0=O::l(c+i);for(int y=0;y<e;y++){T*d=W+(size_t)mp*(z+y)+i;O::s(d,O::fn(l0,f[y],O::l(d)));}}}}
    const int k2=k+b;if(k2>=n)break;
    // rows: swaps, solve and update, column strips of 2 vectors
    const int c0=k2/w*w;for(int j=0;j<b;j++)if(pv[j]!=j){T*x=A+(size_t)ld*(k+j),*y=A+(size_t)ld*(k+pv[j]);for(int i=c0;i<n;i+=w){v a=O::l(x+i),c=O::l(y+i);O::s(x+i,c);O::s(y+i,a);}}
    alignas(64) T Lr[6*NBK];
    for(int q=c0;q<n;q+=2*w){v u[NBK][2];for(int a=0;a<b;a++){T*r=A+(size_t)ld*(k+a)+q;v x=O::l(r),y=O::l(r+w);for(int e=0;e<a;e++){v t=O::b(W[(size_t)mp*e+a]);x=O::fn(t,u[e][0],x);y=O::fn(t,u[e][1],y);}u[a][0]=x;u[a][1]=y;}
      for(int i=k2;i<n;i+=6){const int h=std::min(6,n-i);T*r=A+(size_t)ld*i+q;const T*l=W+(i-k);
        if(h==6){v x[6],y[6];
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){x[z]=O::l(r+(size_t)ld*z);y[z]=O::l(r+(size_t)ld*z+w);}
          #pragma GCC unroll 16
          for(int a=0;a<b;a++){const v p0=u[a][0],p1=u[a][1];const T*la=l+(size_t)mp*a;
            #pragma GCC unroll 6
            for(int z=0;z<6;z++){v t=O::b(la[z]);x[z]=O::fn(t,p0,x[z]);y[z]=O::fn(t,p1,y[z]);}}
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){O::s(r+(size_t)ld*z,x[z]);O::s(r+(size_t)ld*z+w,y[z]);}}
        else for(int z=0;z<h;z++){v x=O::l(r+(size_t)ld*z),y=O::l(r+(size_t)ld*z+w);for(int a=0;a<b;a++){v t=O::b(l[(size_t)mp*a+z]);x=O::fn(t,u[a][0],x);y=O::fn(t,u[a][1],y);}O::s(r+(size_t)ld*z,x);O::s(r+(size_t)ld*z+w,y);}}}}
  return lg;}
static double ldet(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=((M+15)&~15)+16;double*a=f.A.data();a+=(-(intptr_t)a>>3)&7;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.P[s][(size_t)M*j],8*M);lg+=lur<double,8>(a,M,ld);}return lg;}
static double tri3(const V&Vc,int n){static thread_local V w3;w3.assign(n,0.);double*w=w3.data();const double*v=Vc.data();for(int c=0;c<NC;c++)for(int d=0;d<=c;d++){double t=S.T[c][d]*(c==d?1:2);if(t==0)continue;const double*a=v+c*3*n,*b=v+d*3*n;
  #pragma omp simd
  for(int i=0;i<n;i++)w[i]+=t*(a[i]*b[i]+a[n+i]*b[n+i]+a[2*n+i]*b[2*n+i]);}
  double f=0;const double q=S.cap,iq=1/q;
  #pragma omp simd reduction(+:f)
  for(int i=0;i<n;i++)f+=std::tanh(w[i]*iq);
  return q*f;}
static double shells(const double C[2][256],const double Q[2][256]){double lg=0;for(int k=0;k<S.nG;k++){double Ct=C[0][k]+C[1][k],Qt=Q[0][k]+Q[1][k],Cs=C[0][k]-C[1][k],Qs=Q[0][k]-Q[1][k];lg+=S.pc[S.sh[k]]*(Ct*Ct+Qt*Qt-S.n)+S.ps[S.sh[k]]*(Cs*Cs+Qs*Qs-S.n);}return lg;}
static double jas(const double*R,F&f){
  const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5*L;const bool fcc=S.type==1,tri=S.tri;double*X=f.X[0].data(),*Y=f.X[1].data(),*Z=f.X[2].data(),*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;
  for(int i=0;i<n;i++){yx[i]=X[i]=R[3*i];yy[i]=Y[i]=R[3*i+1];yz[i]=Z[i]=R[3*i+2];}memset(f.Vc.data(),0,8*f.Vc.size());double u2=0;
  for(int i=1;i<n;i++)for(int s=0;s<2;s++){int j0=(s==0&&i>=m)?m:0,j1=s==0?i:(i>=m?m:0);if(j1<=j0)continue;const int je=j0+((j1-j0+7)&~7);const double*cu=S.cu[s],*ce=S.ce[s];const double xi=X[i],yi=Y[i],zi=Z[i];double*v=&f.Vc[NB*s*3*n];double bx=0,by=0,bz=0;
    double c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,c6=0,c7=0,c8=0,c9=0,c10=0,c11=0;double*v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*v10=v+10*n,*v11=v+11*n;
    #pragma omp simd reduction(+:u2,bx,by,bz,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11)
    for(int j=j0;j<je;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];DIST(a,b,c)double x=std::sqrt(a*a+b*b+c*c)*iLc;x=x<1?x:1.;double q=j<j1?x-1:0.,q3=q*q*q,e=q3*POLY8(ce,x);u2+=q3*POLY9(cu,x);double t;
      t=e*a;bx+=t;yx[j]-=t;t=e*b;by+=t;yy[j]-=t;t=e*c;bz+=t;yz[j]-=t;
      double f0=q3,f1=f0*x,f2=f1*x,f3=f2*x;
      t=f0*a;c0+=t;v0[j]-=t;t=f0*b;c1+=t;v1[j]-=t;t=f0*c;c2+=t;v2[j]-=t;t=f1*a;c3+=t;v3[j]-=t;t=f1*b;c4+=t;v4[j]-=t;t=f1*c;c5+=t;v5[j]-=t;
      t=f2*a;c6+=t;v6[j]-=t;t=f2*b;c7+=t;v7[j]-=t;t=f2*c;c8+=t;v8[j]-=t;t=f3*a;c9+=t;v9[j]-=t;t=f3*b;c10+=t;v10[j]-=t;t=f3*c;c11+=t;v11[j]-=t;}
    yx[i]+=bx;yy[i]+=by;yz[i]+=bz;v0[i]+=c0;v1[i]+=c1;v2[i]+=c2;v3[i]+=c3;v4[i]+=c4;v5[i]+=c5;v6[i]+=c6;v7[i]+=c7;v8[i]+=c8;v9[i]+=c9;v10[i]+=c10;v11[i]+=c11;}
  f.u2=u2;double lg=u2;
  for(int k=0;k<S.nG;k++){double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2];double*c=f.co.data(),*s=f.si.data();
    #pragma omp simd
    for(int i=0;i<n;i++){double p=kx*X[i]+ky*Y[i]+kz*Z[i];c[i]=std::cos(p);s[i]=std::sin(p);}
    double a=0,b=0,c2=0,d=0;for(int i=0;i<m;i++){a+=c[i];b+=s[i];}for(int i=m;i<n;i++){c2+=c[i];d+=s[i];}f.C[0][k]=a;f.C[1][k]=c2;f.Q[0][k]=b;f.Q[1][k]=d;}
  lg+=shells(f.C,f.Q);if(tri)lg+=tri3(f.Vc,n);
  return lg;}
static double tri3f(const std::vector<float>&Vc,int n){static thread_local std::vector<float> w3;w3.assign(n,0.f);float*w=w3.data();const float*v=Vc.data();for(int c=0;c<NC;c++)for(int d=0;d<=c;d++){float t=(float)S.T[c][d]*(c==d?1:2);if(t==0)continue;const float*a=v+c*3*n,*b=v+d*3*n;
  #pragma omp simd
  for(int i=0;i<n;i++)w[i]+=t*(a[i]*b[i]+a[n+i]*b[n+i]+a[2*n+i]*b[2*n+i]);}
  float f=0;const float q=S.cap,iq=1/q;
  #pragma omp simd reduction(+:f)
  for(int i=0;i<n;i++)f+=std::tanh(w[i]*iq);
  return q*f;}
static double jasf(const double*R,F&f){
  const int n=S.n,m=S.m;const float L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5f*L;const bool fcc=S.type==1,tri=S.tri;float*X=f.XF.data(),*Y=X+n+16,*Z=Y+n+16,*yx=f.YF.data(),*yy=yx+n+16,*yz=yy+n+16,*VV=f.VF.data();
  float cuf[2][KU],cef[2][KE];for(int s=0;s<2;s++){for(int k=0;k<KU;k++)cuf[s][k]=S.cu[s][k];for(int k=0;k<KE;k++)cef[s][k]=S.ce[s][k];}
  for(int i=0;i<n;i++){X[i]=R[3*i];Y[i]=R[3*i+1];Z[i]=R[3*i+2];}std::fill(f.YF.begin(),f.YF.end(),0.f);std::fill(f.VF.begin(),f.VF.end(),0.f);double us=0;
  for(int i=1;i<n;i++)for(int s=0;s<2;s++){float u2=0;int j0=(s==0&&i>=m)?m:0,j1=s==0?i:(i>=m?m:0);if(j1<=j0)continue;const int je=j0+((j1-j0+15)&~15);const float*cu=cuf[s],*ce=cef[s];const float xi=X[i],yi=Y[i],zi=Z[i];float*v=&VV[NB*s*3*n];float bx=0,by=0,bz=0;
    float c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,c6=0,c7=0,c8=0,c9=0,c10=0,c11=0;float*v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*v10=v+10*n,*v11=v+11*n;
    #pragma omp simd reduction(+:u2,bx,by,bz,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11)
    for(int j=j0;j<je;j++){float a=xi-X[j],b=yi-Y[j],c=zi-Z[j];DISTF(a,b,c)float x=std::sqrt(a*a+b*b+c*c)*iLc;x=x<1?x:1.f;float q=j<j1?x-1:0.f,q3=q*q*q,e=q3*POLY8(ce,x);u2+=q3*POLY9(cu,x);float t;
      t=e*a;bx+=t;yx[j]-=t;t=e*b;by+=t;yy[j]-=t;t=e*c;bz+=t;yz[j]-=t;
      float f0=q3,f1=f0*x,f2=f1*x,f3=f2*x;
      t=f0*a;c0+=t;v0[j]-=t;t=f0*b;c1+=t;v1[j]-=t;t=f0*c;c2+=t;v2[j]-=t;t=f1*a;c3+=t;v3[j]-=t;t=f1*b;c4+=t;v4[j]-=t;t=f1*c;c5+=t;v5[j]-=t;
      t=f2*a;c6+=t;v6[j]-=t;t=f2*b;c7+=t;v7[j]-=t;t=f2*c;c8+=t;v8[j]-=t;t=f3*a;c9+=t;v9[j]-=t;t=f3*b;c10+=t;v10[j]-=t;t=f3*c;c11+=t;v11[j]-=t;}
    yx[i]+=bx;yy[i]+=by;yz[i]+=bz;v0[i]+=c0;v1[i]+=c1;v2[i]+=c2;v3[i]+=c3;v4[i]+=c4;v5[i]+=c5;v6[i]+=c6;v7[i]+=c7;v8[i]+=c8;v9[i]+=c9;v10[i]+=c10;v11[i]+=c11;us+=u2;}
  for(int i=0;i<n;i++){f.Y[i]=R[3*i]+yx[i];f.Y[n+i]=R[3*i+1]+yy[i];f.Y[2*n+i]=R[3*i+2]+yz[i];}double lg=us;
  for(int k=0;k<S.nG;k++){const float kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2];float a=0,b=0,c2=0,d=0;
    #pragma omp simd reduction(+:a,b)
    for(int i=0;i<m;i++){float p=kx*X[i]+ky*Y[i]+kz*Z[i];a+=std::cos(p);b+=std::sin(p);}
    #pragma omp simd reduction(+:c2,d)
    for(int i=m;i<n;i++){float p=kx*X[i]+ky*Y[i]+kz*Z[i];c2+=std::cos(p);d+=std::sin(p);}
    f.C[0][k]=a;f.C[1][k]=c2;f.Q[0][k]=b;f.Q[1][k]=d;}
  lg+=shells(f.C,f.Q);if(tri)lg+=tri3f(f.VF,n);return lg;}
static double det64(F&f){const int n=S.n;const double*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;for(int s=0;s<2;s++)for(int i=0;i<S.ms[s];i++){int o=S.off[s]+i;orb(&f.P[s][(size_t)S.ms[s]*i],yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}return ldet(f);}
static inline void orbf(float*p,double*ph,double yx,double yy,double yz,const double*k,int nk){p[0]=1;const double t=2*M_PI,it=1/t;
  #pragma omp simd
  for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz;ph[a]=f-t*std::nearbyint(f*it);}
  float*c=p+1,*s=p+1+nk;
  #pragma omp simd
  for(int a=0;a<nk;a++){float f=(float)ph[a];c[a]=std::cos(f);s[a]=std::sin(f);}}
static double ldetf(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=((M+15)&~15)+16;float*a=f.Af.data();a+=(-(intptr_t)a>>2)&15;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.Pf[s][(size_t)M*j],4*M);lg+=lur<float,8>(a,M,ld);}return lg;}
static double det32(F&f,const F*f0){const int n=S.n;const double*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;for(int s=0;s<2;s++){const int M=S.ms[s];for(int l=0;l<M;l++){int o=S.off[s]+l;float*p=&f.Pf[s][(size_t)M*l];
    if(f0&&yx[o]==f0->Y[o]&&yy[o]==f0->Y[n+o]&&yz[o]==f0->Y[2*n+o])memcpy(p,&f0->Pf[s][(size_t)M*l],4*M);else orbf(p,f.ph.data(),yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}}return ldetf(f);}
static double value(const double*R,F&f){double l=jas(R,f);return l+det64(f);}
// one-electron move of electron i to (xn,yn,zn): fills g from f, returns the new log|psi|
static double jas1(const F&f,F&g,int i,const double*rn){
  const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,iLc=1/S.Lc,hf=.5*L;const bool fcc=S.type==1,tri=S.tri;for(int a=0;a<3;a++)memcpy(g.X[a].data(),f.X[a].data(),8*n);memcpy(g.Vc.data(),f.Vc.data(),8*f.Vc.size());memcpy(g.Y.data(),f.Y.data(),24*n);
  const double*X=f.X[0].data(),*Y=f.X[1].data(),*Z=f.X[2].data();double*yx=g.Y.data(),*yy=yx+n,*yz=yy+n;const double xo=X[i],yo=Y[i],zo=Z[i],xn=rn[0],yn=rn[1],zn=rn[2];double u2=f.u2,Yi[3]={xn,yn,zn},Vi[2][12];char*ch=g.ch.data();
  for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];const double*cu=S.cu[s],*ce=S.ce[s];double*v=&g.Vc[NB*s*3*n];double bx=0,by=0,bz=0,c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,c6=0,c7=0,c8=0,c9=0,c10=0,c11=0;double*v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*v10=v+10*n,*v11=v+11*n;
    #pragma omp simd reduction(+:u2,bx,by,bz,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11)
    for(int j=j0;j<j0+mc;j++){double on=j==i?0.:1.;double a=xn-X[j],b=yn-Y[j],c=zn-Z[j];DIST(a,b,c)double x=std::sqrt(a*a+b*b+c*c)*iLc;x=x<1?x:1.;double q=x-1,q3=on*q*q*q,e=q3*POLY8(ce,x);
      double a_=xo-X[j],b_=yo-Y[j],c_=zo-Z[j];DIST(a_,b_,c_)double x_=std::sqrt(a_*a_+b_*b_+c_*c_)*iLc;x_=x_<1?x_:1.;double p=x_-1,p3=on*p*p*p,e_=p3*POLY8(ce,x_);u2+=q3*POLY9(cu,x)-p3*POLY9(cu,x_);double t;
      t=e*a;bx+=t;yx[j]+=e_*a_-t;t=e*b;by+=t;yy[j]+=e_*b_-t;t=e*c;bz+=t;yz[j]+=e_*c_-t;
      double f0=q3,f1=f0*x,f2=f1*x,f3=f2*x,h0=p3,h1=h0*x_,h2=h1*x_,h3=h2*x_;
      t=f0*a;c0+=t;v0[j]+=h0*a_-t;t=f0*b;c1+=t;v1[j]+=h0*b_-t;t=f0*c;c2+=t;v2[j]+=h0*c_-t;t=f1*a;c3+=t;v3[j]+=h1*a_-t;t=f1*b;c4+=t;v4[j]+=h1*b_-t;t=f1*c;c5+=t;v5[j]+=h1*c_-t;
      t=f2*a;c6+=t;v6[j]+=h2*a_-t;t=f2*b;c7+=t;v7[j]+=h2*b_-t;t=f2*c;c8+=t;v8[j]+=h2*c_-t;t=f3*a;c9+=t;v9[j]+=h3*a_-t;t=f3*b;c10+=t;v10[j]+=h3*b_-t;t=f3*c;c11+=t;v11[j]+=h3*c_-t;}
    Yi[0]+=bx;Yi[1]+=by;Yi[2]+=bz;double z[12]={c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11};memcpy(Vi[s],z,sizeof z);}
  yx[i]=Yi[0];yy[i]=Yi[1];yz[i]=Yi[2];for(int s=0;s<2;s++)for(int l=0;l<12;l++)g.Vc[(NB*s*3+l)*n+i]=Vi[s][l];g.X[0][i]=xn;g.X[1][i]=yn;g.X[2][i]=zn;g.u2=u2;double lg=u2;
  int sp=i>=m;double*co=g.co.data(),*si=g.si.data();const double*G=S.G.data();const int nG=S.nG;double*Cn=g.C[sp],*Qn=g.Q[sp];const double*Co=f.C[sp],*Qo=f.Q[sp];memcpy(g.C[1-sp],f.C[1-sp],8*nG);memcpy(g.Q[1-sp],f.Q[1-sp],8*nG);
  #pragma omp simd
  for(int k=0;k<nG;k++){double p=G[3*k]*xn+G[3*k+1]*yn+G[3*k+2]*zn,q=G[3*k]*xo+G[3*k+1]*yo+G[3*k+2]*zo;Cn[k]=Co[k]+std::cos(p)-std::cos(q);Qn[k]=Qo[k]+std::sin(p)-std::sin(q);}
  lg+=shells(g.C,g.Q);if(tri)lg+=tri3(g.Vc,n);
  return lg;}
static double move1(const F&f,F&g,int i,const double*rn){double l=jas1(f,g,i,rn);return l+det64(g);}
// Same chain as with double precision throughout. A decision compares 2 (m - l) with log(u). m and l use single precision determinants; if the two sides
// are closer than MG, both determinants are recomputed in double precision. stat: decisions, recomputed ones, largest |single - double| seen on them.
static const double MG=0.02; static double ST[3]={0,0,0}; extern "C" void mstat(double*o){for(int i=0;i<3;i++){o[i]=ST[i];ST[i]=0;}}
extern "C" void metro(int nw,double*R,double*lp,int nmv,double step,int mode,uint64_t seed,double*acc){const int N=3*S.n,n=S.n;double n0=0,n1=0,mxd=0;
  #pragma omp parallel reduction(+:n0,n1) reduction(max:mxd)
  {ftz();F f0,f1,f2;F*f=&f0,*g=&f1,*h2=&f2;V x(N);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N,jl=jas(r,*f),dl=det32(*f,nullptr),el=0;bool he=false;int a=0,since=0;
    // jl: Jastrow part of the present state; dl, el: its determinants in single and (if he) double precision
    auto decide=[&](double jm,double&dm,double&em,bool&hm){double lu=std::log(ud(rng)),d=2*(jm+dm-jl-dl);hm=false;n0++;if(std::fabs(lu-d)>MG)return lu<d;n1++;em=det64(*g);hm=true;if(!he){el=det64(*f);he=true;mxd=std::max(mxd,std::fabs(el-dl));}mxd=std::max(mxd,std::fabs(em-dm));return lu<2*(jm+em-jl-el);};
    for(int t=0;t<nmv;t++){double jm,dm,em=0;bool hm;if(mode==0){for(int i=0;i<N;i++)x[i]=r[i]+step*nd(rng);for(int i=0;i<N;i+=3)wrap3(&x[i]);jm=jas(x.data(),*g);dm=det32(*g,nullptr);
        double lu=std::log(ud(rng)),d=2*(jm+dm-jl-dl);bool ok=lu<d;hm=false;n0++;if(std::fabs(lu-d)<=MG){n1++;em=det64(*g);hm=true;if(!he){value(r,*h2);el=ldet(*h2);he=true;mxd=std::max(mxd,std::fabs(el-dl));}mxd=std::max(mxd,std::fabs(em-dm));ok=lu<2*(jm+em-jl-el);}
        if(ok){memcpy(r,x.data(),8*N);jl=jm;dl=dm;el=em;he=hm;a++;}}
      else{int e=(int)(ud(rng)*n);double q[3];for(int c=0;c<3;c++)q[c]=r[3*e+c]+step*nd(rng);wrap3(q);jm=jas1(*f,*g,e,q);dm=det32(*g,f);if(decide(jm,dm,em,hm)){memcpy(r+3*e,q,24);jl=jm;dl=dm;el=em;he=hm;a++;std::swap(f,g);if(++since==100){jl=jas(r,*f);dl=det32(*f,nullptr);he=false;since=0;}}}}
    lp[k]=value(r,*f);acc[k]=a/(double)nmv;}}
  ST[0]+=n0;ST[1]+=n1;ST[2]=std::max(ST[2],mxd);}
extern "C" void logs(int nw,const double*R,double*lp){
  #pragma omp parallel
  {ftz();F f;
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++)lp[k]=value(R+(size_t)k*3*S.n,f);}}
extern "C" double drift(const double*R,int nmv,double step,uint64_t seed){ // incremental against fresh value after nmv accepted one-electron moves
  F f0,f1;F*f=&f0,*g=&f1;int N=3*S.n;V r(R,R+N);std::mt19937_64 rng(seed);std::normal_distribution<double> nd;double l=value(r.data(),*f);for(int t=0;t<nmv;t++){int e=rng()%S.n;double q[3];for(int c=0;c<3;c++)q[c]=r[3*e+c]+step*nd(rng);wrap3(q);l=move1(*f,*g,e,q);memcpy(&r[3*e],q,24);std::swap(f,g);}return l-value(r.data(),f0);}
