// 2D square-cell states of upstream #95 and #141: Slater-Jastrow-backflow with four gated short-range blocks, vector fields,
// charge structure factor and Gaussian crowding. Works in units of rs.
#define DIM 2
#include <type_traits>
#include "hv.hpp"
#define NDN (N-NUP)
constexpr int MM=(NUP+7)/8*8;
struct Par{double L,rs,rc;double u[2][16],eta[2][16];int nu,neta;int nk;double k[128][2];
  int nm;double m[64][2],cm[64];int nw;double wv[800][2],cw[800];       // base charge modes, structure-factor modes of the outer block (half sets)
  double t30[4][30],off[4],scale[4];int kind[4];                          // blocks: patch, residual (gate), inner, outer (asinh)
  double ig,fz[3][3],a1,a2,a3,rnode;} par;                               // rnode: extra displacement of the Slater coordinates along the second field
static double kvf[256];
template<class Q> IN Q polyc(const Q&r,const Q&cut3,const double*c,int n){Q v;cst(v,c[n-1]);for(int i=n-2;i>=0;i--)v=v*r+V(1)*c[i];return cut3*v;}
IN P operator+(P a,vd s){a.v+=s;return a;}
template<class S> IN S outerf(const S&a,int kind,double sc){double w=val(a)/sc,h=1/sqrt(1+w*w),u=w*h,h3=h*h*h,F,D1,D2;
  if(kind){F=asinh(w);D1=h;D2=-w*h3;}else{F=asinh(w)+u*u*u/6+.175*u*u*u*u*u;D1=h+(.5*u*u+.875*u*u*u*u)*h3;D2=-w*h3+(u+3.5*u*u*u)*h3*h3+(.5*u*u+.875*u*u*u*u)*3*h*h*(-w*h3);}
  double q=kind?1:sc;if constexpr(std::is_same_v<S,double>)return q*F;else return fun(a,q*F,q*D1/sc,q*D2/sc/sc);}
template<class S> static void wave(const double X[2][NP],int nm,const double(*m)[2],const double*c,double k0,S&o){static thread_local AL double pc[2][40][NP],ps[2][40][NP];int mx=1;for(int k=0;k<nm;k++)mx=std::max(mx,(int)std::max(fabs(m[k][0]),fabs(m[k][1])));
  for(int a=0;a<2;a++){for(int j=0;j<NP;j++){pc[a][0][j]=1;ps[a][0][j]=0;}for(int j=0;j<NP;j+=8){vd p=vload(X[a]+j)*k0;vstore(pc[a][1]+j,vcos(p));vstore(ps[a][1]+j,vsin(p));}
    for(int k=2;k<=mx;k++)for(int j=0;j<NP;j++){pc[a][k][j]=pc[a][k-1][j]*pc[a][1][j]-ps[a][k-1][j]*ps[a][1][j];ps[a][k][j]=pc[a][k-1][j]*ps[a][1][j]+ps[a][k-1][j]*pc[a][1][j];}}
  for(int k=0;k<nm;k++){int a=abs((int)m[k][0]),b=abs((int)m[k][1]);double sa=m[k][0]<0?-1:1,sb=m[k][1]<0?-1:1;AL double C[NP],Z[NP];double c0=0,s0=0;
    _Pragma("omp simd reduction(+:c0,s0)") for(int j=0;j<N;j++){double ca=pc[0][a][j],za=sa*ps[0][a][j],cb=pc[1][b][j],zb=sb*ps[1][b][j];C[j]=ca*cb-za*zb;Z[j]=ca*zb+za*cb;c0+=C[j];s0+=Z[j];}
    double v=c[k]*(c0*c0+s0*s0-N);if constexpr(std::is_same_v<S,double>)o+=v;else{double kx=k0*m[k][0],ky=k0*m[k][1],G2=kx*kx+ky*ky;o.v+=v;o.l+=c[k]*(-2*G2*(c0*c0+s0*s0)+2*N*G2);_Pragma("omp simd") for(int j=0;j<N;j++){double q=2*c[k]*(-c0*Z[j]+s0*C[j]);o.g[j]+=q*kx;o.g[NP+j]+=q*ky;}}}}
template<class Q,class S> void eval(const double*x,S&out,double&sign){const Par&p=par;const double L=p.L,iL=1/L,kk=2*M_PI/L,irs=1/p.rs;constexpr bool jet=!std::is_same_v<S,double>;
  static thread_local AL double X[2][NP];for(int i=0;i<NP;i++)for(int a=0;a<2;a++)X[a][i]=i<N?x[2*i+a]*irs:0;
  static thread_local S y[N][DIM],A[16],U[3][2],cs;S s0,B[4];zero(s0);for(auto&b:B)zero(b);sign=1;
  wave<S>(X,p.nm,p.m,p.cm,kk,s0);wave<S>(X,p.nw,p.wv,p.cw,kk,B[3]);
  for(int i=0;i<N;i++){for(int a=0;a<2;a++){zero(y[i][a]);if constexpr(!jet)y[i][a]=X[a][i];else{y[i][a].v=X[a][i];y[i][a].g[a*NP+i]=1;}}for(auto&a:A)zero(a);for(auto&u:U){zero(u[0]);zero(u[1]);}zero(cs);
    for(int jv=0;jv<NV;jv++){int j0=8*jv;__mmask8 off=0,same=0;for(int q=0;q<8;q++){int j=j0+q;if(j<N&&j!=i){off|=1<<q;if((j<NUP)==(i<NUP))same|=1<<q;}}if(!off)continue;__mmask8 anti=off&~same;
      vd dx=X[0][i]-vload(X[0]+j0),dy=X[1][i]-vload(X[1]+j0);dx-=L*vround(dx*iL);dy-=L*vround(dy*iL);dx=sel(off,dx,V(.01*L));dy=sel(off,dy,V(.01*L));
      Q dX,dY,zz;var(dX,dx,0);var(dY,dy,1);cst(zz,0);Q r2=dX*dX+dY*dY,r=Sqrt(r2)*p.rs;Q pr=zz,pb[4]={zz,zz,zz,zz};
      __mmask8 in=lt(val(r),V(p.rc))&off;if(in){Q t=r+V(-p.rc);Q c3=sel(in,t*t*t,zz);pr=sel(same,polyc(r,c3,p.u[0],p.nu),sel(anti,polyc(r,c3,p.u[1],p.nu),zz));Q e=sel(same,polyc(r,c3,p.eta[0],p.neta),sel(anti,polyc(r,c3,p.eta[1],p.neta),zz));acc(y[i][0],i,jv,e*dX);acc(y[i][1],i,jv,e*dY);}
      {Q ux=dX*(1/3.),uy=dY*(1/3.),t=ux*ux+uy*uy;__mmask8 ia=lt(val(t),V(1))&off;if(ia){Q o=1.-t;Q hs[5];hs[0]=sel(ia,o*o*o,zz);Q tt=t-.42;for(int k=1;k<5;k++)hs[k]=hs[k-1]*tt;Q t2=t*t,h00=hs[0]*hs[0],h01=hs[0]*hs[1],h11=hs[1]*hs[1];
        Q d1[3]={h00*t,h01*t,h11*t},d2[3]={h00*t2,h01*t2,h11*t2};
        for(int b=0;b<4;b++){const double*c=p.t30[b];Q ps=zz,pa=zz;for(int k=0;k<5;k++){ps=ps+hs[k]*(c[k]+c[5+k]);pa=pa+hs[k]*(c[k]-c[5+k]);}
          double e[2][3][2]={};int q=10;for(int l=0;l<2;l++)for(int k=0;k<4;k++)for(int m=0;m<=k;m++,q++){int h=(k&1)+(m&1);double sg=((k>>1)!=(m>>1))?-1:1;e[l][h][0]+=c[q];e[l][h][1]+=sg*c[q];}
          for(int h=0;h<3;h++){ps=ps+d1[h]*(-2*e[0][h][0])+d2[h]*(-e[1][h][0]);pa=pa+d1[h]*(-2*e[0][h][1])+d2[h]*(-e[1][h][1]);}
          pb[b]=pb[b]+sel(same,ps,sel(anti,pa,zz));}
        Q txx=ux*ux-uy*uy,txy=ux*uy;for(int h1=0;h1<2;h1++){Q f[4]={hs[h1]*ux,hs[h1]*uy,hs[h1]*txx,hs[h1]*txy};for(int c=0;c<4;c++){acc(A[h1*8+c],i,jv,sel(same,f[c],zz));acc(A[h1*8+4+c],i,jv,sel(anti,f[c],zz));}}}}
      {Q ax=dX*kk,ay=dY*kk;Q vx=1.-Cos(ax),vy=1.-Cos(ay);Q vx2=vx*vx,vy2=vy*vy;Q t=(vx+vy+(vx2+vy2)*(1/6.)+(vx2*vx+vy2*vy)*(2/45.))*(1/(kk*kk));Q sx=Sin(ax)*(1.+vx*(1/3.)+vx2*(2/15.))*(1/kk),sy=Sin(ay)*(1.+vy*(1/3.)+vy2*(2/15.))*(1/kk);
        Q rr=Sqrt(t*2.+.09),g=Exp(t*(-2.));Q w=Inv(1.+rr*2.5)*3.5;Q R[3]={g,g*t*2.,w*w*Inv(rr)};Q s2=sx*sx+sy*sy;for(int a=0;a<3;a++){acc(U[a][0],i,jv,sel(off,R[a]*sx,zz));acc(U[a][1],i,jv,sel(off,R[a]*sy,zz));}
        pb[2]=pb[2]+sel(off,g*g*s2*(-2*p.ig),zz);Q z=zz;for(int a=0;a<3;a++)for(int b=0;b<3;b++)z=z+R[a]*R[b]*(-2*p.fz[a][b]);z=z*s2;
        Q c=Exp(t*(-2/2.25));z=z+c*p.a1+c*c*(p.a2-2*p.a3);pb[3]=pb[3]+sel(off,z,zz);acc(cs,i,jv,sel(off,c,zz));}
      if constexpr(!jet){s0+=.5*hsum(pr);for(int b=0;b<4;b++)B[b]+=.5*hsum(pb[b]);}
      else{auto put=[&](J&s,const P&f){s.v+=.5*hsum(f.v);s.l+=hsum(f.l);for(int a=0;a<2;a++)s.g[a*NP+i]+=hsum(f.g[a]);};put(s0,pr);for(int b=0;b<4;b++)put(B[b],pb[b]);}}
    if(p.rnode!=0)for(int d=0;d<2;d++)axpy(y[i][d],p.rnode,U[1][d]);
    static thread_local S C[4][4];for(int h=0;h<2;h++)for(int c=0;c<4;c++){C[h][c]=A[h*8+c];C[2+h][c]=A[h*8+c];axpy(C[h][c],1,A[h*8+4+c]);axpy(C[2+h][c],-1,A[h*8+4+c]);}
    int q=10;for(int l=0;l<2;l++)for(int k=0;k<4;k++)for(int m=0;m<=k;m++,q++){S t;zero(t);if(!l){addmul(t,1,C[k][0],C[m][0]);addmul(t,1,C[k][1],C[m][1]);}else{addmul(t,.5,C[k][2],C[m][2]);addmul(t,2,C[k][3],C[m][3]);}for(int b=0;b<4;b++)if(p.t30[b][q]!=0)axpy(B[b],p.t30[b][q],t);}
    for(int d=0;d<2;d++){addmul(B[2],p.ig,U[0][d],U[0][d]);for(int a=0;a<3;a++)for(int b=0;b<=a;b++)addmul(B[3],a==b?p.fz[a][a]:p.fz[a][b]+p.fz[b][a],U[a][d],U[b][d]);}addmul(B[3],p.a3,cs,cs);}
  out=s0;for(int b=0;b<4;b++){B[b]=B[b]+p.off[b];axpy(out,1,outerf(B[b],p.kind[b],p.scale[b]));}
  pwdet<MM>(kvf,(NUP-1)/2,0,NUP,y,out,sign);if constexpr(NDN>0)pwdet<MM>(kvf,(NDN-1)/2,NUP,NDN,y,out,sign);
  if constexpr(jet){out.l*=irs*irs;LP out.g[q]*=irs;}}
static void kvinit(){for(int i=0;i<par.nk;i++){kvf[2*i]=par.k[i][0];kvf[2*i+1]=par.k[i][1];}}
#include "drive.hpp"
