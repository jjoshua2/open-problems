// 2D square-cell Slater-Jastrow-backflow states with three-body, bispectrum, angular and periodic-field Jastrow layers.
// One code for the entries built on patunz's state; which layers are on comes from the parameters (par.py fills them).
#define DIM 2
#include <type_traits>
#include "hv.hpp"
#ifndef NUP
#error NUP
#endif
#define NDN (N-NUP)
constexpr int MM=(NUP+7)/8*8;
struct Par{
  double L,Lc,rs; double u[2][16],eta[2][16]; int nu,neta;          // [0] same spin, [1] opposite; full polynomials in bohr
  int nG; double G[128][2],pG[128],qG[128];                          // half set of G, coefficient of |rho|^2-n and of |rho_s|^2-n
  int nk; double k[128][2];                                          // orbitals (both spins use a prefix) half set
  int three,nw3; double w[5],wLc; double cq[5][7][3];                    // three-body: coefficient of pp,pa,aa (pair diagonal removed) for z^m
  int ext; double cx[3][5],cb[3][5],c4[3][5],sat[3][7];              // extension: cross width, bispectrum, quartic
  int ang; double t30[30],toff,tRs;                                  // gated angular block
  int field; double cf[4][5],cl,c0;                                  // periodic-field layer: 4 widths x (same pair, anti pair, pp, aa, pa), weight of three+ext, constant
  int agp; int nb; double kb[128][2]; int sb[128]; double bcs[16],g1; // singlet pairing determinant
  double capw; int nn,H; double nw[12][64],nb_[64],na[64];           // capped displacement Jastrow; neural Jastrow on 12 neighbour features
  int bf; double bw[12][8],bb[8],bc[6][9];                            // neural backflow
  int ntri,nvec;                                                      // three-wave density Jastrow (tables below)
  int v9; double v9h,v9a2,v9c2,v9a1,v9c1,v9l1,v9c,v9s; int v9first,v9n;  // Gaussian path layer
  int nkdn;
  double tcap;                                                       // limit of the three-body exponent of each electron (0: none)
} par;
static double kvf[256];
static int TR[40000][5];static double TV[512][2],TC[8192];static double TK[40000][4];
template<class Q> IN Q polyc(const Q&r,const Q&cut3,const double*c,int n){Q v;cst(v,c[n-1]);for(int i=n-2;i>=0;i--)v=v*r+V(1)*c[i];return cut3*v;}
IN P operator+(P a,vd s){a.v+=s;return a;} IN P operator-(P a,vd s){a.v-=s;return a;}
static const int MS5[5]={1,2,3,4,6},BA[5]={1,1,2,2,3},BB[5]={1,2,2,4,3};
template<class S> IN S bounded(const S&a,double s){ // a/(1+(a/s)^6)^(1/6)
  double q=val(a)/s,q2=q*q,q6=q2*q2*q2,B=1+q6,f=val(a)*pow(B,-1./6),f1=pow(B,-7./6),f2=-7*q2*q2*q/s*pow(B,-13./6);
  if constexpr(std::is_same_v<S,double>)return f;else return fun(a,f,f1,f2);}
template<class S> IN S gate(const S&a){double w=val(a)/2,h=1/sqrt(1+w*w),u=w*h,h3=h*h*h; // 2(asinh w+u^3/6+.175u^5)
  double F=2*(asinh(w)+u*u*u/6+.175*u*u*u*u*u); // du/dw=h^3, dh/dw=-w h^3
  double D1=h+(.5*u*u+.875*u*u*u*u)*h3; double D2=-w*h3+(u+3.5*u*u*u)*h3*h3+(.5*u*u+.875*u*u*u*u)*3*h*h*(-w*h3);
  if constexpr(std::is_same_v<S,double>)return F;else return fun(a,F,D1,D2*.5);}
static const double NC[6]={.18,.55,1.05,1.8,3.,5.},NW[6]={.23,.34,.50,.75,1.1,1.6},BE[3]={.35,1.,2.8};
IN void lin(double&o,double v,const double*q,const double*g,const double*,int m){o+=v;}
// o += scalar function of the jets q[0..m) with value v, gradient g and Hessian h
IN void lin(J&o,double v,const J*q,const double*g,const double*h,int m){o.v+=v;for(int a=0;a<m;a++)if(g[a]!=0||1){o.l+=g[a]*q[a].l;double c=g[a];_Pragma("omp simd") for(int z=0;z<D;z++)o.g[z]+=c*q[a].g[z];}
  for(int a=0;a<m;a++)for(int b=0;b<=a;b++)o.l+=(a==b?1:2)*h[a*m+b]*dot(q[a].g,q[b].g);}
template<class S> IN S cap(const S&a){ // a below 4, bounded by 8
  double w=val(a),t=w-4,f=w,f1=1,f2=0;if(t>0){double z=1+t*t/16,s=1/sqrt(z);f=4+t*s;f1=s*s*s;f2=-3*t/16*s*s*s*s*s;}
  if constexpr(std::is_same_v<S,double>)return f;else return fun(a,f,f1,f2);}
template<class S> void triads(const double X[2][NP],S&out){const Par&p=par;int nv=p.nvec;const double rn=1/sqrt((double)N),k0=2*M_PI/p.L;
  static thread_local AL double c[512][NP],s[512][NP],R[2][512],I[2][512],dR[2][512],dI[2][512];
  for(int k=0;k<nv;k++){double kx=TV[k][0]*k0,ky=TV[k][1]*k0;vd r0=V(0),r1=V(0),i0=V(0),i1=V(0);
    for(int j=0;j<NP;j+=8){vd ph=vload(X[0]+j)*kx+vload(X[1]+j)*ky,C=vcos(ph),Z=vsin(ph);vd u,d;for(int q=0;q<8;q++){u[q]=j+q<NUP;d[q]=j+q>=NUP&&j+q<N;}vstore(c[k]+j,C);vstore(s[k]+j,Z);r0+=C*(u+d);r1+=C*(u-d);i0+=Z*(u+d);i1+=Z*(u-d);}
    R[0][k]=hsum(r0)*rn;R[1][k]=hsum(r1)*rn;I[0][k]=hsum(i0)*rn;I[1][k]=hsum(i1)*rn;}
  constexpr bool jet=!std::is_same_v<S,double>;if(jet){memset(dR,0,sizeof dR);memset(dI,0,sizeof dI);}
  double v=0,l=0;for(int t=0;t<p.ntri;t++){const int*T=TR[t];int y=T[3];double w=TC[T[4]],aR=R[y][T[0]],aI=I[y][T[0]],bR=R[y][T[1]],bI=I[y][T[1]],cR=R[0][T[2]],cI=I[0][T[2]];
    double abR=aR*bR-aI*bI,abI=aR*bI+aI*bR,f=abR*cR-abI*cI;v+=w*f;
    if(jet){const double*q=TK[t];l-=w*(q[0]*f+2*rn*(q[1]*(cR*cR+cI*cI)+q[2]*(bR*bR+bI*bI)+q[3]*(aR*aR+aI*aI)));
      dR[0][T[2]]+=w*abR;dI[0][T[2]]-=w*abI;dR[y][T[0]]+=w*(bR*cR-bI*cI);dI[y][T[0]]-=w*(bR*cI+bI*cR);dR[y][T[1]]+=w*(aR*cR-aI*cI);dI[y][T[1]]-=w*(aR*cI+aI*cR);}}
  if constexpr(!jet)out+=v;else{out.v+=v;out.l+=l*k0*k0;for(int k=0;k<nv;k++){double kx=TV[k][0]*k0*rn,ky=TV[k][1]*k0*rn;for(int j=0;j<N;j++){double e=j<NUP?1:-1,r=dR[0][k]+e*dR[1][k],i=dI[0][k]+e*dI[1][k],g=-r*s[k][j]+i*c[k][j];out.g[j]+=g*kx;out.g[NP+j]+=g*ky;}}}}
// phi(d) = 2c theta(dx) theta(dy), theta(d) = sum_m exp(-(d+m)^2/lam); z in box units. U = sum_{i<j} phi + const is added to u with
// weight wu; if hs != 0 every position moves by hs * sum_j grad phi(z_i - z_j)
template<class S> void gstep(S (*z)[2],double lam,double c2,double hs,double wu,S&u){constexpr bool jet=!std::is_same_v<S,double>;
  static thread_local AL double X[2][NP],W[2][2][N][NP],LZ[2][NP];static thread_local S o[N][2];for(int i=0;i<N;i++)for(int a=0;a<2;a++)X[a][i]=val(z[i][a]);for(int j=N;j<NP;j++)X[0][j]=X[1][j]=0;
  if constexpr(jet)for(int i=0;i<N;i++)for(int a=0;a<2;a++)for(int j=0;j<N;j++)for(int b=0;b<2;b++)W[a][b][i][j]=(j<=i)?dot(z[i][a].g,z[j][b].g):0;
  if constexpr(jet)for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int a=0;a<2;a++)for(int b=0;b<2;b++)W[a][b][i][j]=W[b][a][j][i];
  double U=0,il=1/lam;
  for(int i=0;i<N;i++){vd gx=V(0),gy=V(0),hx=V(0),hy=V(0),tu=V(0),su=V(0);AL double row[3][NP];if(jet)memset(row,0,sizeof row);double sr[3]={0,0,0};
    for(int j0=0;j0<N;j0+=8){__mmask8 off=0;for(int q=0;q<8;q++)if(j0+q<N&&j0+q!=i)off|=1<<q;if(!off)continue;vd d[2]={X[0][i]-vload(X[0]+j0),X[1][i]-vload(X[1]+j0)};vd T[2][4];
      for(int a=0;a<2;a++){d[a]-=vround(d[a]);for(int k=0;k<4;k++)T[a][k]=V(0);for(int m=-1;m<=1;m++){vd r=d[a]+m,w=vexp(r*r*(-il)),t=r*(-2*il);T[a][0]+=w;T[a][1]+=t*w;if(jet){T[a][2]+=(t*t-2*il)*w;T[a][3]+=t*(t*t-6*il)*w;}}}
      vd f=sel(off,T[0][0]*T[1][0]*c2,V(0)),fx=sel(off,T[0][1]*T[1][0]*c2,V(0)),fy=sel(off,T[0][0]*T[1][1]*c2,V(0));su+=f;gx+=fx;gy+=fy;
      if constexpr(jet){vd fxx=sel(off,T[0][2]*T[1][0]*c2,V(0)),fxy=sel(off,T[0][1]*T[1][1]*c2,V(0)),fyy=sel(off,T[0][0]*T[1][2]*c2,V(0));
        vd K[3];for(int k=0;k<3;k++)K[k]=V(0);for(int q=0;q<8;q++){int j=j0+q;if(j>=N)break;K[0][q]=W[0][0][i][i]-2*W[0][0][i][j]+W[0][0][j][j];K[2][q]=W[1][1][i][i]-2*W[1][1][i][j]+W[1][1][j][j];K[1][q]=W[0][1][i][i]-W[0][1][i][j]-W[1][0][i][j]+W[0][1][j][j];}
        tu+=fxx*K[0]+2*fxy*K[1]+fyy*K[2];
        if(hs!=0){vd a=sel(off,T[0][3]*T[1][0]*c2,V(0)),b=sel(off,T[0][2]*T[1][1]*c2,V(0)),c=sel(off,T[0][1]*T[1][2]*c2,V(0)),e=sel(off,T[0][0]*T[1][3]*c2,V(0));hx+=a*K[0]+2*b*K[1]+c*K[2];hy+=b*K[0]+2*c*K[1]+e*K[2];
          vstore(row[0]+j0,fxx);vstore(row[1]+j0,fxy);vstore(row[2]+j0,fyy);sr[0]+=hsum(fxx);sr[1]+=hsum(fxy);sr[2]+=hsum(fyy);}}}
    U+=.5*hsum(su);double g[2]={hsum(gx),hsum(gy)};
    if constexpr(jet){u.l+=.5*wu*hsum(tu);if(wu!=0)for(int a=0;a<2;a++){double c=wu*g[a];u.l+=c*z[i][a].l;LP u.g[q]+=c*z[i][a].g[q];}
      if(hs!=0)for(int a=0;a<2;a++){J&r=o[i][a];r=z[i][a];r.v+=hs*g[a];r.l+=hs*(a?hsum(hy):hsum(hx));for(int b=0;b<2;b++)axpy(r,hs*sr[a+b],z[i][b]);r.v-=hs*(sr[a]*z[i][0].v+sr[a+1]*z[i][1].v);
        for(int b=0;b<2;b++)for(int j=0;j<N;j++){double c=-hs*row[a+b][j];if(c==0)continue;r.l+=c*z[j][b].l;LP r.g[q]+=c*z[j][b].g[q];}}}
    else if(hs!=0)for(int a=0;a<2;a++)o[i][a]=z[i][a]+hs*g[a];}
  double t0=0;for(int m=-1;m<=1;m++)t0+=exp(-m*m*il);U+=.5*c2*N*t0*t0-.5*N;if constexpr(jet)u.v+=wu*U;else u+=wu*U;
  if(hs!=0)for(int i=0;i<N;i++)for(int a=0;a<2;a++)z[i][a]=o[i][a];}
// singlet pairing determinant det G, G_ij = g(y_i - y_j), i up, j down
constexpr int MU=(NUP+7)/8*8;
IN double pairg(double dx,double dy,double*g,double*h){const Par&p=par;double v=1;if(g){g[0]=g[1]=h[0]=h[1]=h[2]=0;}
  for(int k=0;k<p.nb;k++){double a=p.kb[k][0],b=p.kb[k][1],c=2*(p.sb[k]<0?1.:p.bcs[p.sb[k]]),ph=a*dx+b*dy,C=c*cos(ph);v+=C;if(g){double S=c*sin(ph);g[0]-=a*S;g[1]-=b*S;h[0]-=a*a*C;h[1]-=a*b*C;h[2]-=b*b*C;}}
  double q=M_PI/p.L,iq=1/(q*q),z=1/(2*p.rs*p.rs),sx=sin(q*dx),sy=sin(q*dy),e=p.g1*exp(-z*iq*(sx*sx+sy*sy));v+=e;
  if(g){double ux=-z/q*sin(2*q*dx),uy=-z/q*sin(2*q*dy);g[0]+=e*ux;g[1]+=e*uy;h[0]+=e*(ux*ux-2*z*cos(2*q*dx));h[1]+=e*ux*uy;h[2]+=e*(uy*uy-2*z*cos(2*q*dy));}return v;}
template<class S> void agpdet(const S(*y)[DIM],S&out,double&sign){if constexpr(NDN==NUP){static thread_local AL double G[MU*MU],I[MU*MU],T[MU*MU],G1[2][MU*MU],G2[3][MU*MU];double sg;
  if constexpr(std::is_same_v<S,double>){for(int i=0;i<NUP;i++)for(int j=0;j<NUP;j++)G[i*MU+j]=pairg(y[i][0]-y[NUP+j][0],y[i][1]-y[NUP+j][1],nullptr,nullptr);out+=lu_inv<MU>(G,G,NUP,sg,false);sign*=sg;}
  else{for(int i=0;i<NUP;i++)for(int j=0;j<NUP;j++){double g[2],h[3];G[i*MU+j]=pairg(y[i][0].v-y[NUP+j][0].v,y[i][1].v-y[NUP+j][1].v,g,h);for(int b=0;b<2;b++)G1[b][i*MU+j]=g[b];for(int b=0;b<3;b++)G2[b][i*MU+j]=h[b];}
    memcpy(T,G,sizeof G);out.v+=lu_inv<MU>(T,I,NUP,sg,true);sign*=sg;static thread_local double A[2][NUP][NUP],B[2][NUP][NUP],C[2][2][NUP][NUP],W[2][2][N][N];const int n=NUP;
    for(int b=0;b<2;b++)for(int c=0;c<2;c++)for(int i=0;i<N;i++)for(int j=0;j<N;j++)W[b][c][i][j]=dot(y[i][b].g,y[j][c].g);
    for(int b=0;b<2;b++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){double s=0,t=0;for(int k=0;k<n;k++){s+=G1[b][i*MU+k]*I[k*MU+j];t+=I[i*MU+k]*G1[b][k*MU+j];}A[b][i][j]=s;B[b][i][j]=t;}
    for(int b=0;b<2;b++)for(int c=0;c<2;c++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){double s=0;for(int k=0;k<n;k++)s+=A[b][i][k]*G1[c][k*MU+j];C[b][c][i][j]=s;}
    double l=0;for(int b=0;b<2;b++)for(int i=0;i<n;i++){double a=A[b][i][i],d=-B[b][i][i];l+=a*y[i][b].l+d*y[n+i][b].l;const J&u=y[i][b],&w=y[n+i][b];LP out.g[q]+=a*u.g[q]+d*w.g[q];}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){auto K=[&](int b,int c){return W[b][c][i][i]-W[b][c][i][n+j]-W[c][b][i][n+j]+W[b][c][n+j][n+j];};l+=I[j*MU+i]*(G2[0][i*MU+j]*K(0,0)+2*G2[1][i*MU+j]*K(0,1)+G2[2][i*MU+j]*K(1,1));
      for(int b=0;b<2;b++)for(int c=0;c<2;c++)l-=W[b][c][i][j]*A[b][i][j]*A[c][j][i]+W[b][c][n+i][n+j]*B[b][j][i]*B[c][i][j]-2*W[b][c][i][n+j]*C[b][c][i][j]*I[j*MU+i];}
    out.l+=l;}}}
template<class Q,class S> void eval(const double*x,S&out,double&sign){
  const Par&p=par;const double L=p.L,iL=1/L,Lc=p.Lc,wL2=1/(p.wLc*p.wLc),kk=2*M_PI/L;
  static thread_local AL double X[2][NP];for(int i=0;i<N;i++){X[0][i]=x[2*i];X[1][i]=x[2*i+1];}
  for(int i=N;i<NP;i++)X[0][i]=X[1][i]=0;
  static thread_local S y[N][DIM]; S s0,s1,s2,wi;zero(s0);zero(s1);zero(s2);sign=1;
  const int hasp=1,hasa=NDN>0;
  // density waves
  if(p.nG){static thread_local AL double c[NP],s[NP];
    for(int g=0;g<p.nG;g++){double gx=p.G[g][0],gy=p.G[g][1],G2=gx*gx+gy*gy;
      for(int j=0;j<NP;j+=8){vd ph=vload(X[0]+j)*gx+vload(X[1]+j)*gy;vstore(c+j,vcos(ph));vstore(s+j,vsin(ph));}
      for(int t=0;t<2;t++){double cf=t?p.qG[g]:p.pG[g];if(cf==0)continue;double C=0,Z=0;
        for(int j=0;j<N;j++){double e=t&&j>=NUP?-1:1;C+=e*c[j];Z+=e*s[j];}
        double v=cf*(C*C+Z*Z-N);
        if constexpr(std::is_same_v<S,double>)s0+=v;else{s0.v+=v;s0.l+=cf*(-2*G2*(C*C+Z*Z)+2*N*G2);
          for(int j=0;j<N;j++){double e=t&&j>=NUP?-1:1,q=2*cf*e*(-C*s[j]+Z*c[j]);s0.g[j]+=q*gx;s0.g[NP+j]+=q*gy;}}}}}
  const int n3=p.nw3?p.nw3:3;constexpr int NZ=5*7*4,NA=2*2*4,NF=4*2*2;
  static thread_local S Z[NZ],A[NA],F[NF],Qn[12],Vb[6][2];
  for(int i=0;i<N;i++){
    for(int a=0;a<2;a++){zero(y[i][a]);if constexpr(std::is_same_v<S,double>)y[i][a]=X[a][i];else{y[i][a].v=X[a][i];y[i][a].g[a*NP+i]=1;}}
    if(p.tcap>0)zero(wi);
    if(p.three)for(int z=0;z<28*n3;z++)zero(Z[z]); if(p.ang)for(int z=0;z<NA;z++)zero(A[z]); if(p.field)for(int z=0;z<NF;z++)zero(F[z]);if(p.nn)for(int z=0;z<12;z++)zero(Qn[z]);if(p.bf)for(int z=0;z<6;z++){zero(Vb[z][0]);zero(Vb[z][1]);}
    for(int jv=0;jv<NV;jv++){int j0=8*jv;__mmask8 off=0,same=0;for(int q=0;q<8;q++){int j=j0+q;if(j<N&&j!=i)off|=1<<q;if(j<N&&j!=i&&((j<NUP)==(i<NUP)))same|=1<<q;}
      if(!off)continue;__mmask8 anti=off&~same;
      vd dx=X[0][i]-vload(X[0]+j0),dy=X[1][i]-vload(X[1]+j0),mx=dx-L*vround(dx*iL),my=dy-L*vround(dy*iL);
      mx=sel(off,mx,V(1e-3*L));my=sel(off,my,V(1e-3*L));
      Q dX,dY,zero_;var(dX,mx,0);var(dY,my,1);cst(zero_,0);Q r2=dX*dX+dY*dY,r=Sqrt(r2);
      __mmask8 in=lt(val(r),V(Lc))&off;Q pr0=zero_,pr1=zero_,pr2=zero_; // pair sums over all ordered pairs, halved below
      if(in){Q t=r-V(1)*Lc;Q c3=sel(in,t*t*t,zero_);
        Q us=polyc(r,c3,p.u[0],p.nu),ua=polyc(r,c3,p.u[1],p.nu);pr0=pr0+sel(same,us,sel(anti,ua,zero_));
        Q es=polyc(r,c3,p.eta[0],p.neta),ea=polyc(r,c3,p.eta[1],p.neta);Q e=sel(same,es,sel(anti,ea,zero_));
        acc(y[i][0],i,jv,e*dX);acc(y[i][1],i,jv,e*dY);}
      if(p.three){__mmask8 iw=lt(val(r2),V(p.wLc*p.wLc))&off;if(iw){
        Q ct=1.-r2*wL2;ct=sel(iw,ct*ct*ct,zero_);Q g[5],zr[7],zi[7],r2m[7];cst(zr[0],1);cst(zi[0],0);cst(r2m[0],1);
        double sc=1/p.rs;Q ux=dX*sc,uy=dY*sc,rr=r2*(sc*sc);for(int m=1;m<7;m++){zr[m]=zr[m-1]*ux-zi[m-1]*uy;zi[m]=zr[m-1]*uy+zi[m-1]*ux;r2m[m]=r2m[m-1]*rr;}
        for(int w=0;w<n3;w++){double iw2=1/p.w[w];g[w]=Exp(r2*(-.5*iw2*iw2))*ct;double sm=1,iwr=p.rs*iw2;
          for(int m=0;m<7;m++,sm*=iwr){if(m==5&&!p.cq[w][5][0]&&!p.cq[w][5][1]&&!p.cq[w][5][2])continue;Q tr=g[w]*zr[m]*sm,ti=g[w]*zi[m]*sm;S*z=Z+4*(7*w+m);
            acc(z[0],i,jv,sel(same,tr,zero_));if(m)acc(z[1],i,jv,sel(same,ti,zero_));if(hasa){acc(z[2],i,jv,sel(anti,tr,zero_));if(m)acc(z[3],i,jv,sel(anti,ti,zero_));}
            Q d2=g[w]*g[w]*r2m[m]*(sm*sm);if(p.cq[w][m][0]||p.cq[w][m][2])pr1=pr1+sel(same,d2*(-2*p.cq[w][m][0]),sel(anti,d2*(-2*p.cq[w][m][2]),zero_));}}
        if(p.ext){const int I1[3]={0,0,1},I2[3]={1,2,2};for(int c=0;c<3;c++){Q g12=g[I1[c]]*g[I2[c]];Q sum=zero_;double f=p.rs*p.rs/(p.w[I1[c]]*p.w[I2[c]]);
          for(int m=0;m<5;m++)sum=sum+r2m[MS5[m]]*(p.cx[c][m]*pow(f,MS5[m]));pr1=pr1+sel(off,g12*sum*(-2.),zero_);}}}}
      if(p.ang){double sc=1/(3*p.tRs);Q ux=dX*sc,uy=dY*sc,t=ux*ux+uy*uy;__mmask8 ia=lt(val(t),V(1))&off;if(ia){
        Q o=1.-t;Q h=sel(ia,o*o*o,zero_),hs[5];hs[0]=h;Q tt=t-.42;for(int k=1;k<5;k++)hs[k]=hs[k-1]*tt;
        Q ps=zero_,pa=zero_;for(int k=0;k<5;k++){ps=ps+hs[k]*(p.t30[k]+p.t30[5+k]);pa=pa+hs[k]*(p.t30[k]-p.t30[5+k]);}
        Q t2=t*t;Q h00=hs[0]*hs[0],h01=hs[0]*hs[1],h11=hs[1]*hs[1];
        // diagonals: W_k W_m with W=(h0,h1,s h0,s h1)
        int q=10;for(int l=1;l<=2;l++){Q dg=zero_,da=zero_;for(int k=0;k<4;k++)for(int m=0;m<=k;m++,q++){const Q&hh=(k&1)+(m&1)==0?h00:(k&1)+(m&1)==1?h01:h11;double sg=((k>>1)!=(m>>1))?-1:1;dg=dg+hh*p.t30[q];da=da+hh*(sg*p.t30[q]);}
          double cf=l==1?-2.:-1.;const Q&tl=l==1?t:t2;ps=ps+dg*tl*cf;pa=pa+da*tl*cf;}
        pr2=pr2+sel(same,ps,sel(anti,pa,zero_));
        Q txx=ux*ux-uy*uy,txy=ux*uy;
        for(int h1=0;h1<2;h1++){Q f[4]={hs[h1]*ux,hs[h1]*uy,hs[h1]*txx,hs[h1]*txy};for(int c=0;c<4;c++){acc(A[h1*8+c],i,jv,sel(same,f[c],zero_));if(hasa)acc(A[h1*8+4+c],i,jv,sel(anti,f[c],zero_));}}}}
      if(p.field){double kb=kk;Q sx=Sin(dX*kb),sy=Sin(dY*kb),cx=Cos(dX*kb),cy=Cos(dY*kb);double ik=1/(kb*p.rs);Q t=(2.-cx-cy)*(ik*ik);sx=sx*ik;sy=sy*ik;Q s2=sx*sx+sy*sy;
        const double W[4]={.48,.68,.95,1.35};for(int w=0;w<4;w++){Q g=Exp(t*(-1/(W[w]*W[w])));Q g2=g*g*s2;const double*c=p.cf[w];
          pr1=pr1+sel(same,(g*c[0]-g2*(2*c[2]))*1.,sel(anti,(g*c[1]-g2*(2*c[3]))*1.,zero_));
          Q fx=g*sx,fy=g*sy;acc(F[4*w],i,jv,sel(same,fx,zero_));acc(F[4*w+1],i,jv,sel(same,fy,zero_));if(hasa){acc(F[4*w+2],i,jv,sel(anti,fx,zero_));acc(F[4*w+3],i,jv,sel(anti,fy,zero_));}}}
      if(p.nn){double kh=M_PI/L;Q sx=Sin(dX*kh),sy=Sin(dY*kh);Q sb=(sx*sx+sy*sy)*(N/(M_PI*M_PI));
        for(int c=0;c<6;c++){Q z=(sb-NC[c])*(1/NW[c]);Q f=Exp(z*z*(-.5))*.5;acc(Qn[c],i,jv,sel(same,f,zero_));if(hasa)acc(Qn[6+c],i,jv,sel(anti,f,zero_));}
        if(p.bf){Q vx=Sin(dX*kk)*(1/(2*M_PI)),vy=Sin(dY*kk)*(1/(2*M_PI));for(int c=0;c<3;c++){Q f=Exp(sb*(-BE[c]));Q fx=f*vx,fy=f*vy;acc(Vb[c][0],i,jv,sel(same,fx,zero_));acc(Vb[c][1],i,jv,sel(same,fy,zero_));if(hasa){acc(Vb[3+c][0],i,jv,sel(anti,fx,zero_));acc(Vb[3+c][1],i,jv,sel(anti,fy,zero_));}}}}
      if(p.tcap>0){acc(wi,i,jv,pr1*.5);pr1=zero_;}
      // pair sums: half of every ordered pair; the one-sided accumulation below is symmetric over (i,j)
      if constexpr(std::is_same_v<S,double>){s0+=.5*hsum(pr0);s1+=.5*hsum(pr1);s2+=.5*hsum(pr2);}
      else{S*ss[3]={&s0,&s1,&s2};Q*pp[3]={&pr0,&pr1,&pr2};for(int c=0;c<3;c++){ss[c]->v+=.5*hsum(pp[c]->v);ss[c]->l+=hsum(pp[c]->l);for(int a=0;a<2;a++)ss[c]->g[a*NP+i]+=hsum(pp[c]->g[a]);}}
    }
    // per-electron nonlinear parts
    if(p.three){for(int w=0;w<n3;w++)for(int m=0;m<7;m++){const double*c=p.cq[w][m];S*z=Z+4*(7*w+m);S&to=p.tcap>0?wi:s1;for(int q=0;q<(m?2:1);q++){if(c[0])addmul(to,c[0],z[q],z[q]);if(hasa){if(c[1])addmul(to,c[1],z[q],z[2+q]);if(c[2])addmul(to,c[2],z[2+q],z[2+q]);}}}
      if(p.tcap>0)axpy(s1,p.tcap,Tanh(wi*(1/p.tcap)));
      if(p.ext){if(hasa)for(int z=0;z<21;z++){axpy(Z[4*z],1,Z[4*z+2]);axpy(Z[4*z+1],1,Z[4*z+3]);}
        const int I1[3]={0,0,1},I2[3]={1,2,2};for(int c=0;c<3;c++)for(int m=0;m<5;m++)for(int q=0;q<2;q++)addmul(s1,p.cx[c][m],Z[4*(7*I1[c]+MS5[m])+q],Z[4*(7*I2[c]+MS5[m])+q]);
        static thread_local S T[7][2];for(int w=0;w<3;w++){for(int m5=0;m5<5;m5++){int m=MS5[m5];S&a=Z[4*(7*w+m)],&b=Z[4*(7*w+m)+1];S q=a*a+b*b;double s=p.sat[w][m];S h=q*(1/(s*s))+1.;S ih=Inv(Sqrt(h))*(1/s);T[m][0]=a*ih;T[m][1]=b*ih;S qq=q*(1/(s*s))*Inv(h);addmul(s1,p.c4[w][m5],qq,qq);}
          for(int b=0;b<5;b++){double c=p.cb[w][b];if(!c)continue;S*a1=T[BA[b]],*a2=T[BB[b]],*a3=T[BA[b]+BB[b]];S re=a1[0]*a2[0]-a1[1]*a2[1],im=a1[0]*a2[1]+a1[1]*a2[0];addmul(s1,c,re,a3[0]);addmul(s1,c,im,a3[1]);}}}}
    if(p.capw!=0){S q;zero(q);for(int a=0;a<2;a++){S f=y[i][a];if constexpr(std::is_same_v<S,double>)f-=X[a][i];else{f.v-=X[a][i];f.g[a*NP+i]-=1;}addmul(q,.5*p.capw,f,f);}axpy(s0,1,cap(q));}
    if(p.nn){double g[12]={0},h[144]={0},v=0;for(int u=0;u<p.H;u++){double z=p.nb_[u];for(int c=0;c<12;c++)z+=val(Qn[c])*p.nw[c][u];double t=tanh(z),a=p.na[u],d1=a*(1-t*t),d2=-2*t*d1;v+=a*t;
        if constexpr(!std::is_same_v<S,double>)for(int c=0;c<12;c++){g[c]+=d1*p.nw[c][u];for(int e=0;e<=c;e++)h[12*c+e]+=d2*p.nw[c][u]*p.nw[e][u];}}
      lin(s0,v,Qn,g,h,12);
      if(p.bf){S hh[8];for(int u=0;u<8;u++){S z;zero(z);z=z+p.bb[u];for(int c=0;c<12;c++)axpy(z,p.bw[c][u],Qn[c]);hh[u]=Tanh(z);}
        for(int c=0;c<6;c++){S m;zero(m);m=m+p.bc[c][0];for(int u=0;u<8;u++)axpy(m,p.bc[c][1+u],hh[u]);for(int a=0;a<2;a++)addmul(y[i][a],L,Vb[c][a],m);}}}
    if(p.ang){static thread_local S B[4][4];for(int h=0;h<2;h++)for(int c=0;c<4;c++){B[h][c]=A[h*8+c];B[2+h][c]=A[h*8+c];if(hasa){axpy(B[h][c],1,A[h*8+4+c]);axpy(B[2+h][c],-1,A[h*8+4+c]);}}
      int q=10;for(int l=1;l<=2;l++)for(int k=0;k<4;k++)for(int m=0;m<=k;m++,q++){double c=p.t30[q];if(l==1){addmul(s2,c,B[k][0],B[m][0]);addmul(s2,c,B[k][1],B[m][1]);}else{addmul(s2,.5*c,B[k][2],B[m][2]);addmul(s2,2*c,B[k][3],B[m][3]);}}}
    if(p.field)for(int w=0;w<4;w++)for(int a=0;a<2;a++){const double*c=p.cf[w];addmul(s1,c[2],F[4*w+a],F[4*w+a]);if(hasa){addmul(s1,c[3],F[4*w+2+a],F[4*w+2+a]);addmul(s1,2*c[4],F[4*w+a],F[4*w+2+a]);}}
  }
  if(p.ntri)triads<S>(X,s0);
  out=s0; if(p.field){s1=s1+p.c0;out=out+bounded(s1,1.5);}else out=out+s1;
  if(p.ang){s2=s2+p.toff;out=out+gate(s2);}
  if(p.v9){double iL2=1/L,hs=p.v9s*p.v9h,c2=2*p.v9c;S no;zero(no);for(int i=0;i<N;i++)for(int a=0;a<2;a++)y[i][a]=y[i][a]*iL2;for(int k=0;k<p.v9n;k++)gstep<S>(y,p.v9l1/2,c2,hs,0,no);for(int i=0;i<N;i++)for(int a=0;a<2;a++)y[i][a]=y[i][a]*L;
    static thread_local S z[N][DIM];for(int i=0;i<N;i++)for(int a=0;a<2;a++){zero(z[i][a]);if constexpr(std::is_same_v<S,double>)z[i][a]=X[a][i]*iL2;else{z[i][a].v=X[a][i]*iL2;z[i][a].g[a*NP+i]=iL2;}}
    int ns=p.v9n;for(int k=0;k<=ns;k++){double wa=p.v9first?k==0:k==ns,wm=k>0&&k<ns?1./(ns-1):0;gstep<S>(z,p.v9l1,c2,0,-2*(wa*p.v9a1+wm*p.v9c1),out);gstep<S>(z,p.v9l1/2,c2,k<ns?hs:0,-2*(wa*p.v9a2+wm*p.v9c2),out);}}
  if(p.agp)agpdet<S>(y,out,sign);else{pwdet<MM>(kvf,(NUP-1)/2,0,NUP,y,out,sign);if constexpr(NDN>0)pwdet<MM>(kvf,(NDN-1)/2,NUP,NDN,y,out,sign);}
}
extern "C" void set_triads(const int*t,const double*v,const double*c,int nt,int nv,int nc){memcpy(TR,t,sizeof(int)*5*nt);memcpy(TV,v,sizeof(double)*2*nv);memcpy(TC,c,sizeof(double)*nc);
  for(int i=0;i<nt;i++){const double*a=TV[TR[i][0]],*b=TV[TR[i][1]],*d=TV[TR[i][2]];auto D2=[](const double*x,const double*y){return x[0]*y[0]+x[1]*y[1];};TK[i][0]=D2(a,a)+D2(b,b)+D2(d,d);TK[i][1]=D2(a,b);TK[i][2]=D2(a,d);TK[i][3]=D2(b,d);}}
static void kvinit(){for(int i=0;i<par.nk;i++){kvf[2*i]=par.k[i][0];kvf[2*i+1]=par.k[i][1];}}
#include "drive.hpp"
