// Fast CPU kernels: 3D electron gas, unpolarized, simple cubic cell, Gamma point.
// log|psi| = sum_{i<j} u_s(r) + sum_shell (pc |rho_G|^2 + ps |sigma_G|^2) + sum_i cap tanh(w_i/cap), w_i = sum_cd T_cd V_ic.V_id + log|det_up(y)| + log|det_dn(y)|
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
struct Sys{int n,m,S,nG,nk; double L,Lc,cu[2][KU],ce[2][KE],pc[32],ps[32],T[NC][NC]; double cap=2; double bc[32]={0},bs[32]={0}; bool tri,pb=false; std::vector<double> G,k; std::vector<int> sh; double kap,vc; int mm; std::vector<int> ex,ey,ez0,ez1; V ew; };
static Sys S;
extern "C" int nfeat(){return 2*KU+2*S.S+NT+2*KE+2*S.S;}
extern "C" void setup(int n,double L,double Lc,int ns,int nG,const double*G,const int*sh,int nk,const double*k,double kapL){
  scipy_openblas_set_num_threads64_(1);S.n=n;S.m=n/2;S.L=L;S.Lc=Lc;S.S=ns;S.nG=nG;S.nk=nk;S.G.assign(G,G+3*nG);S.sh.assign(sh,sh+nG);S.k.assign(k,k+3*nk);
  S.kap=kapL/L;double c=2*M_PI/L,om=L*L*L;int mm=(int)(kapL*5.6/M_PI)+1;double tot=0;S.ex.clear();S.ey.clear();S.ez0.clear();S.ez1.clear();S.ew.clear();
  double cut=5.4*kapL/M_PI;cut*=cut;  // exp(-(pi m/kapL)^2)
  int used=0;for(int a=0;a<=mm;a++)for(int b=-mm;b<=mm;b++){int z0=1e6,z1=-1e6;for(int z=-mm;z<=mm;z++){if(!(a>0||(a==0&&b>0)||(a==0&&b==0&&z>0)))continue;double q=a*a+b*b+z*z;if(q>cut)continue;z0=std::min(z0,z);z1=std::max(z1,z);}
    if(z1<z0)continue;S.ex.push_back(a);S.ey.push_back(b);S.ez0.push_back(z0);S.ez1.push_back(z1);for(int z=z0;z<=z1;z++){double q=(a*a+b*b+z*z)*c*c,w=2*(4*M_PI/om)*std::exp(-q/(4*S.kap*S.kap))/q;S.ew.push_back(w);tot+=w;used=std::max(used,std::max(std::abs(b),std::max(a,std::abs(z))));}}
  S.mm=used;double bg=M_PI/(S.kap*S.kap*om);
  double xi=tot-2*S.kap/std::sqrt(M_PI)-bg;for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int z=-2;z<=2;z++){double r=L*std::sqrt(a*a+b*b+z*z);if(r>0)xi+=std::erfc(S.kap*r)/r;}
  S.vc=-.5*n*(n-1)*bg+.5*n*xi-.5*n*tot;}
extern "C" void setpar(const double*cu,const double*ce,const double*pc,const double*ps,const double*T){memcpy(S.cu,cu,sizeof S.cu);memcpy(S.ce,ce,sizeof S.ce);memcpy(S.pc,pc,8*S.S);memcpy(S.ps,ps,8*S.S);memcpy(S.T,T,sizeof S.T);S.tri=false;for(int i=0;i<64;i++)if(T[i]!=0)S.tri=true;}

struct W{ int n; V w3,f1,f2,U,dx,dy,dz,x, X[3],Y[3],Gd[3],Vc,Wc, ph[2],D[2][3],inv[2],J,K,B[3],work,co,si,cg,sg,cs,ag; std::vector<I> pv;
  W(){n=S.n;int m=S.m;for(V*p:{&dx,&dy,&dz,&x})p->resize(n*n);for(auto&v:X)v.resize(n);for(auto&v:Y)v.resize(n);for(auto&v:Gd)v.resize(n);Vc.resize(NC*3*n);Wc.resize(NC*3*n);U.resize(NC*3*n);w3.resize(n);f1.resize(n);f2.resize(n);for(int s=0;s<2;s++){ph[s].resize(m*m);inv[s].resize(m*m);for(auto&v:D[s])v.resize(m*m);}for(auto&v:B)v.resize(m*m);work.resize(64*m);pv.resize(m);co.resize(n);si.resize(n);}};
static inline void hor(const double*c,int K,double x,double&f,double&f1){double v=0,d=0;for(int k=K-1;k>=0;k--){d=d*x+v;v=v*x+c[k];}double q=x-1,q2=q*q;f=q2*q*v;f1=q2*(3*v+q*d);}
static inline void hor2(const double*c,int K,double x,double&f,double&f1,double&f2){double v=0,d=0,s=0;for(int k=K-1;k>=0;k--){s=s*x+2*d;d=d*x+v;v=v*x+c[k];}double q=x-1,q2=q*q;f=q2*q*v;f1=q2*(3*v+q*d);f2=q*(6*v+6*q*d+q2*s);}

// log|psi| and gradient; leaves y, inverses, G, V in w. det=false skips nothing (kept simple)
static double core(const double*R,double*g,W&w,bool gr=true){
  const int n=S.n,m=S.m;const double L=S.L,iL=1/L,Lc=S.Lc,iLc=1/Lc;double lg=0;
  double*X=w.X[0].data(),*Y=w.X[1].data(),*Z=w.X[2].data();for(int i=0;i<n;i++){X[i]=R[3*i];Y[i]=R[3*i+1];Z[i]=R[3*i+2];}
  memset(g,0,24*n);double u2=0;const bool tri=S.tri;if(tri)memset(w.Vc.data(),0,8*w.Vc.size());
  for(int i=0;i<n;i++){double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];const double xi=X[i],yi=Y[i],zi=Z[i];
    #pragma omp simd
    for(int j=0;j<n;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);dx[j]=a;dy[j]=b;dz[j]=c;xx[j]=std::sqrt(a*a+b*b+c*c)*iLc;}
    xx[i]=2;double gx=0,gy=0,gz=0,bx=0,by=0,bz=0;
    for(int s=0;s<2;s++){int j0=(i<m)==(s==0)?0:m;const double*cu=S.cu[s],*ce=S.ce[s];
      #pragma omp simd reduction(+:u2,gx,gy,gz,bx,by,bz)
      for(int j=j0;j<j0+m;j++){double x=xx[j],on=x<1?1.:0.,xq=x<1?x:1.,u,u1,e,e1;hor(cu,KU,xq,u,u1);hor(ce,KE,xq,e,e1);u2+=u;double q=on*u1/(xq*Lc*Lc);gx+=q*dx[j];gy+=q*dy[j];gz+=q*dz[j];bx+=e*dx[j];by+=e*dy[j];bz+=e*dz[j];}
      if(tri){double a0=0,b0=0,c0=0,a1=0,b1=0,c1=0,a2=0,b2=0,c2=0,a3=0,b3=0,c3=0;
        #pragma omp simd reduction(+:a0,b0,c0,a1,b1,c1,a2,b2,c2,a3,b3,c3)
        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,f0=q*q*q,f1=f0*x,f2=f1*x,f3=f2*x,X_=dx[j],Y_=dy[j],Z_=dz[j];a0+=f0*X_;b0+=f0*Y_;c0+=f0*Z_;a1+=f1*X_;b1+=f1*Y_;c1+=f1*Z_;a2+=f2*X_;b2+=f2*Y_;c2+=f2*Z_;a3+=f3*X_;b3+=f3*Y_;c3+=f3*Z_;}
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
  // plane-wave backflow: y_i += sum_G G [ s_i (bc Ct + bs z_i Cs) - c_i (bc Qt + bs z_i Qs) ]
  if(S.pb){w.cg.resize((size_t)n*S.nG);w.sg.resize((size_t)n*S.nG);w.cs.resize(4*S.nG);for(int k=0;k<S.nG;k++){const double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2],bc=S.bc[S.sh[k]],bs=S.bs[S.sh[k]];double*c=&w.cg[(size_t)k*n],*q=&w.sg[(size_t)k*n];double C[2]={0,0},Q[2]={0,0};
    #pragma omp simd
    for(int i=0;i<n;i++){double p=kx*X[i]+ky*Y[i]+kz*Z[i];c[i]=std::cos(p);q[i]=std::sin(p);}
    for(int i=0;i<n;i++){C[i>=m]+=c[i];Q[i>=m]+=q[i];}
    double*cs=&w.cs[4*k];cs[0]=C[0]+C[1];cs[1]=Q[0]+Q[1];cs[2]=C[0]-C[1];cs[3]=Q[0]-Q[1];
    for(int h=0;h<2;h++){double z=h?-1:1,a=bc*cs[0]+z*bs*cs[2],b=bc*cs[1]+z*bs*cs[3];double*y0=w.Y[0].data(),*y1=w.Y[1].data(),*y2=w.Y[2].data();
      #pragma omp simd
      for(int i=h*m;i<(h+1)*m;i++){double f=q[i]*a-c[i]*b;y0[i]+=kx*f;y1[i]+=ky*f;y2[i]+=kz*f;}}}}
  // determinants: ph[a + m*i]
  I M=m,info,lw=64*m;
  for(int s=0;s<2;s++){double*P=w.ph[s].data();const int nk=S.nk;
    for(int i=0;i<m;i++){double*p=P+(size_t)m*i,*d0=&w.D[s][0][(size_t)m*i],*d1=&w.D[s][1][(size_t)m*i],*d2=&w.D[s][2][(size_t)m*i];double yx=w.Y[0][s*m+i],yy=w.Y[1][s*m+i],yz=w.Y[2][s*m+i];p[0]=1;d0[0]=d1[0]=d2[0]=0;const double*k=S.k.data();
      #pragma omp simd
      for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz,c=std::cos(f),q=std::sin(f);p[1+a]=c;p[1+nk+a]=q;d0[1+a]=-k[3*a]*q;d1[1+a]=-k[3*a+1]*q;d2[1+a]=-k[3*a+2]*q;d0[1+nk+a]=k[3*a]*c;d1[1+nk+a]=k[3*a+1]*c;d2[1+nk+a]=k[3*a+2]*c;}}
    double*A=w.inv[s].data();memcpy(A,P,8*m*m);BL(dgetrf)(&M,&M,A,&M,w.pv.data(),&info);for(int i=0;i<m;i++)lg+=std::log(std::fabs(A[i+m*i]));if(!gr)continue;BL(dgetri)(&M,A,&M,w.pv.data(),w.work.data(),&lw,&info); // inv[i + m*a]
    for(int c=0;c<3;c++)for(int i=0;i<m;i++){double q=0;const double*d=&w.D[s][c][(size_t)m*i];
      #pragma omp simd reduction(+:q)
      for(int a=0;a<m;a++)q+=d[a]*A[i+(size_t)m*a];
      w.Gd[c][s*m+i]=q;}}
  // three-body value and adjoint
  if(tri){double f=0;std::fill(w.w3.begin(),w.w3.end(),0.);for(int c=0;c<NC;c++){double*o=&w.U[c*3*n];memset(o,0,24*n);for(int d=0;d<NC;d++){double t=S.T[c][d];if(t==0)continue;const double*v=&w.Vc[d*3*n];for(int i=0;i<3*n;i++)o[i]+=2*t*v[i];}const double*v=&w.Vc[c*3*n];for(int a=0;a<3;a++)for(int i=0;i<n;i++)w.w3[i]+=.5*o[a*n+i]*v[a*n+i];}
    for(int i=0;i<n;i++){double t=std::tanh(w.w3[i]/S.cap);f+=S.cap*t;w.f1[i]=1-t*t;w.f2[i]=-2*t*(1-t*t)/S.cap;}
    for(int c=0;c<3*NC;c++){const double*u=&w.U[c*n];double*o=&w.Wc[c*n];for(int i=0;i<n;i++)o[i]=u[i]*w.f1[i];}lg+=f;}
  if(!gr)return lg;
  // back-propagation through pairs
  const double*Gx=w.Gd[0].data(),*Gy=w.Gd[1].data(),*Gz=w.Gd[2].data();
  if(S.pb){w.ag.resize(n);double*ag=w.ag.data();for(int k=0;k<S.nG;k++){const double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2],bc=S.bc[S.sh[k]],bs=S.bs[S.sh[k]],*c=&w.cg[(size_t)k*n],*q=&w.sg[(size_t)k*n],*cs=&w.cs[4*k];double A[2]={0,0},B[2]={0,0};
    for(int i=0;i<n;i++){ag[i]=kx*Gx[i]+ky*Gy[i]+kz*Gz[i];A[i>=m]+=ag[i]*c[i];B[i>=m]+=ag[i]*q[i];}
    for(int i=0;i<n;i++){double z=i<m?1:-1,f=ag[i]*(c[i]*(bc*cs[0]+z*bs*cs[2])+q[i]*(bc*cs[1]+z*bs*cs[3]))-(c[i]*(bc*(A[0]+A[1])+z*bs*(A[0]-A[1]))+q[i]*(bc*(B[0]+B[1])+z*bs*(B[0]-B[1])));g[3*i]+=kx*f;g[3*i+1]+=ky*f;g[3*i+2]+=kz*f;}}}
  for(int i=0;i<n;i++){const double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];double gx=Gx[i],gy=Gy[i],gz=Gz[i];
    for(int s=0;s<2;s++){int j0=(i<m)==(s==0)?0:m;const double*ce=S.ce[s];const double ax=Gx[i],ay=Gy[i],az=Gz[i];
      #pragma omp simd reduction(+:gx,gy,gz)
      for(int j=j0;j<j0+m;j++){double x=xx[j],on=x<1?1.:0.,xq=x<1?x:1.,e,e1;hor(ce,KE,xq,e,e1);double a=ax-Gx[j],b=ay-Gy[j],c=az-Gz[j],q=on*e1/(xq*Lc*Lc)*(a*dx[j]+b*dy[j]+c*dz[j]);gx+=e*a+q*dx[j];gy+=e*b+q*dy[j];gz+=e*c+q*dz[j];}
      if(tri){const double*w0=&w.Wc[NB*s*3*n];const double*p00=w0+0*n,q00=p00[i];const double*p01=w0+1*n,q01=p01[i];const double*p02=w0+2*n,q02=p02[i];const double*p10=w0+3*n,q10=p10[i];const double*p11=w0+4*n,q11=p11[i];const double*p12=w0+5*n,q12=p12[i];const double*p20=w0+6*n,q20=p20[i];const double*p21=w0+7*n,q21=p21[i];const double*p22=w0+8*n,q22=p22[i];const double*p30=w0+9*n,q30=p30[i];const double*p31=w0+10*n,q31=p31[i];const double*p32=w0+11*n,q32=p32[i];
        #pragma omp simd reduction(+:gx,gy,gz)
        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,xq=x<1?x:1.,ix=1/xq,X_=dx[j],Y_=dy[j],Z_=dz[j],q2=q*q,z=0,sx=0,sy=0,sz=0,e,a,b,c,xk=1;a=q00-p00[j];b=q01-p01[j];c=q02-p02[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+0*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q10-p10[j];b=q11-p11[j];c=q12-p12[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+1*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q20-p20[j];b=q21-p21[j];c=q22-p22[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+2*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;a=q30-p30[j];b=q31-p31[j];c=q32-p32[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+3*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;z*=ix/(Lc*Lc);gx+=sx+z*X_;gy+=sy+z*Y_;gz+=sz+z*Z_;}}}
    g[3*i]+=gx;g[3*i+1]+=gy;g[3*i+2]+=gz;}
  return lg;}

static double potential(const double*R,W&w){const int n=S.n,m2=S.mm;const double kL=S.kap*S.Lc;double v=S.vc,e=0;
  for(int i=0;i<n;i++){const double*xx=&w.x[(size_t)i*n];
    for(int j=0;j<i;j++){double r=xx[j]*S.Lc;e+=std::erfc(S.kap*r)/r;}}
  v+=e;static thread_local V t[3][2];double c=2*M_PI/S.L;int st=2*m2+1;for(int a=0;a<3;a++){for(int q=0;q<2;q++)t[a][q].resize(st*n);for(int i=0;i<n;i++){double cc=std::cos(c*R[3*i+a]),ss=std::sin(c*R[3*i+a]),p=1,q=0;for(int k=0;k<=m2;k++){t[a][0][(m2+k)*n+i]=t[a][0][(m2-k)*n+i]=p;t[a][1][(m2+k)*n+i]=q;t[a][1][(m2-k)*n+i]=-q;double z=p*cc-q*ss;q=p*ss+q*cc;p=z;}}}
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
  const int n=S.n,m=S.m,N3=3*n,m3=3*m;const double Lc=S.Lc,iL2=1/(Lc*Lc);double lg=core(R,g,w);out[3]=lg;out[0]=potential(R,w);double gg=0;for(int i=0;i<N3;i++)gg+=g[i]*g[i];out[2]=gg;double lap=0;
  double*Fu=F,*Fp=F+2*KU,*Ft=Fp+2*S.S,*Fe=Ft+NT;memset(F,0,8*nfeat());
  const double*Gx=w.Gd[0].data(),*Gy=w.Gd[1].data(),*Gz=w.Gd[2].data();
  w.J.resize((size_t)N3*N3);double*J=w.J.data(); // J[k-coord + N3*(i-coord)] = d y_i / d r_k
  const bool tri=S.tri;
  for(int i=0;i<n;i++){const double*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n],*xx=&w.x[(size_t)i*n];double sm[6]={1,0,0,1,0,1},ly[3]={0,0,0};double*j0p=J+(size_t)N3*3*i,*j1p=j0p+N3,*j2p=j1p+N3;
    double SM[NC][6],LV[NC][3];memset(SM,0,sizeof SM);memset(LV,0,sizeof LV);double MM[2][NB][NB];memset(MM,0,sizeof MM);double gs[3]={0,0,0},g2s=0; // gradient of w_i: own part gs, squared others g2s

    for(int s=0;s<2;s++){int j0=(i<m)==(s==0)?0:m;
      for(int j=j0;j<j0+m;j++){double x=xx[j];if(x>=1){for(int a=0;a<3;a++)j0p[3*j+a]=j1p[3*j+a]=j2p[3*j+a]=0;continue;}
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
      for(int i=0;i<n;i++)for(int s=0;s<2;s++){int j0=(i<m)==(s==0)?0:m;for(int k=0;k<NB;k++){double a=0,b=0,c=0;const double*xx=&w.x[(size_t)i*n],*dx=&w.dx[(size_t)i*n],*dy=&w.dy[(size_t)i*n],*dz=&w.dz[(size_t)i*n];
        #pragma omp simd reduction(+:a,b,c)
        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,f=q*q*q;for(int l=0;l<k;l++)f*=x;a+=f*dx[j];b+=f*dy[j];c+=f*dz[j];}
        double*v=&w.Vc[(k+NB*s)*3*n];v[i]=a;v[i+n]=b;v[i+2*n]=c;}}}
    int t=0;for(int c=0;c<NC;c++)for(int d=c;d<NC;d++,t++){double q=0;const double*a=&w.Vc[c*3*n],*b=&w.Vc[d*3*n];for(int l=0;l<3;l++)for(int i=0;i<n;i++)q+=a[l*n+i]*b[l*n+i]*(tri?w.f1[i]:1.);Ft[t]=q*(c==d?1:2);}}
  for(int k=0;k<S.nG;k++){double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2],k2=kx*kx+ky*ky+kz*kz,C[2]={0,0},Q[2]={0,0};for(int i=0;i<n;i++){double p=kx*w.X[0][i]+ky*w.X[1][i]+kz*w.X[2][i];C[i>=m]+=std::cos(p);Q[i>=m]+=std::sin(p);}
    double a=(C[0]+C[1])*(C[0]+C[1])+(Q[0]+Q[1])*(Q[0]+Q[1])-n,b=(C[0]-C[1])*(C[0]-C[1])+(Q[0]-Q[1])*(Q[0]-Q[1])-n;int s=S.sh[k];Fp[s]+=a;Fp[S.S+s]+=b;lap-=2*k2*(S.pc[s]*a+S.ps[s]*b);}
  {double*Fb=Fe+2*KE;for(int k=0;k<S.nG;k++){const int h=S.sh[k];const double*G=&S.G[3*k],G2=G[0]*G[0]+G[1]*G[1]+G[2]*G[2],bc=S.bc[h],bs=S.bs[h];double C[2]={0,0},Q[2]={0,0};double*c=w.co.data(),*q=w.si.data();for(int i=0;i<n;i++){double p=G[0]*w.X[0][i]+G[1]*w.X[1][i]+G[2]*w.X[2][i];c[i]=std::cos(p);q[i]=std::sin(p);C[i>=m]+=c[i];Q[i>=m]+=q[i];}
    double a=0,b=0;for(int i=0;i<n;i++){double z=i<m?1:-1,ag=G[0]*Gx[i]+G[1]*Gy[i]+G[2]*Gz[i];a+=ag*(q[i]*(C[0]+C[1])-c[i]*(Q[0]+Q[1]));b+=ag*z*(q[i]*(C[0]-C[1])-c[i]*(Q[0]-Q[1]));}
    Fb[h]+=a;Fb[S.S+h]+=b;lap-=2*G2*(bc*a+bs*b);
    if(S.pb)for(int i=0;i<n;i++){double z=i<m?1:-1,own=bc*(c[i]*(C[0]+C[1])+q[i]*(Q[0]+Q[1]))+bs*z*(c[i]*(C[0]-C[1])+q[i]*(Q[0]-Q[1]));for(int u=0;u<3;u++){double*jp=J+(size_t)N3*(3*i+u);const double g0=G[u]*G[0],g1=G[u]*G[1],g2=G[u]*G[2];
      for(int s=0;s<2;s++){double f=bc+bs*z*(s?-1:1);
        #pragma omp simd
        for(int j=s*m;j<(s+1)*m;j++){double t=-f*(c[i]*c[j]+q[i]*q[j]);jp[3*j]+=g0*t;jp[3*j+1]+=g1*t;jp[3*j+2]+=g2*t;}}
      jp[3*i]+=g0*own;jp[3*i+1]+=g1*own;jp[3*i+2]+=g2*own;}}}}
  // determinant curvature
  w.K.resize((size_t)m3*m3);I M3=m3,NN=N3,M=m;double one=1,zero=0;
  for(int s=0;s<2;s++){BL(dsyrk)("U","T",&M3,&NN,&one,J+(size_t)N3*m3*s,&NN,&zero,w.K.data(),&M3);double*K=w.K.data();
    for(int c=0;c<3;c++)BL(dgemm)("T","T",&M,&M,&M,&one,w.D[s][c].data(),&M,w.inv[s].data(),&M,&zero,w.B[c].data(),&M); // B[c][i+m*j]=sum_a D[c][a,i] inv[j,a]
    const double*P=w.ph[s].data(),*A=w.inv[s].data();const int nk=S.nk;auto Kx=[&](int a,int b){return a<=b?K[a+(size_t)m3*b]:K[b+(size_t)m3*a];};double q=0;
    for(int i=0;i<m;i++){double k00=Kx(3*i,3*i),k01=Kx(3*i,3*i+1),k02=Kx(3*i,3*i+2),k11=Kx(3*i+1,3*i+1),k12=Kx(3*i+1,3*i+2),k22=Kx(3*i+2,3*i+2);
      for(int a=0;a<nk;a++){double x=S.k[3*a],y=S.k[3*a+1],z=S.k[3*a+2],kk=x*x*k00+y*y*k11+z*z*k22+2*(x*y*k01+x*z*k02+y*z*k12);q-=kk*(P[1+a+(size_t)m*i]*A[i+(size_t)m*(1+a)]+P[1+nk+a+(size_t)m*i]*A[i+(size_t)m*(1+nk+a)]);}
      for(int j=0;j<=i;j++){double z=0;for(int a=0;a<3;a++)for(int b=0;b<3;b++)z+=w.B[a][i+(size_t)m*j]*w.B[b][j+(size_t)m*i]*(j==i?Kx(3*i+a,3*j+b):K[3*j+b+(size_t)m3*(3*i+a)]);q-=(i==j?1:2)*z;}}
    lap+=q;}
  out[1]=lap;}

extern "C" void setpb(const double*a,const double*b){S.pb=false;for(int i=0;i<S.S;i++){S.bc[i]=a[i];S.bs[i]=b[i];if(a[i]!=0||b[i]!=0)S.pb=true;}}
static inline void ftz(){_mm_setcsr(_mm_getcsr()|0x8040);}
extern "C" void setcap(double c){S.cap=c;}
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
      double h=2*ln;for(int i=0;i<N;i++)h-=.5*p[i]*p[i];if(std::log(ud(rng))<h-h0){for(int i=0;i<N;i++)r[i]=x[i]-S.L*std::floor(x[i]/S.L);g0=g;l=ln;acc+=1;}}
    lp[k]=l;}}
  st[0]=acc/(nw*(double)nt);}

#include "fast.inc"
extern "C" void logs(int nw,const double*R,double*lp){
  #pragma omp parallel
  {ftz();W w;V g(3*S.n);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++)lp[k]=core(R+(size_t)k*3*S.n,g.data(),w,false);}}
