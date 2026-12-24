#define _GNU_SOURCE
// Own-code evaluator/sampler for exact-forward layer SJB, 74e rs20 (Muse adaptation).
// params file: 138 packed + cutoff tcap prof w0 (143 doubles, text)
// pack: u_par8 u_anti8 eta_par8 eta_anti8 p8 ps8 wmix10 tri78 layer0 layer2
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "modes20.h"

#define N 74
#define NU 37
#define NPARAM 138
static const double RS = 20.0;
static int NMODE_USE=676; static int NAMPMODE_USE=112;
static double Lbox;
static const double TAU = 4.7990458270775616;
static const double WP[10] = {1.,1.25,1.5,2.,2.5,3.,3.5,4.,5.,7.};
static const double BETA[6] = {0.65,1.,1.6,2.5,4.,6.5};

typedef struct { double th[NPARAM]; double cutoff,tcap,prof,w0; } Params;

static int load_params(const char*path, Params*p){
  FILE*f=fopen(path,"r"); if(!f){perror(path);return 1;}
  for(int i=0;i<NPARAM;i++) if(fscanf(f,"%lf",&p->th[i])!=1){fprintf(stderr,"short params\n");return 1;}
  if(fscanf(f,"%lf %lf %lf %lf",&p->cutoff,&p->tcap,&p->prof,&p->w0)!=4){fprintf(stderr,"short extra\n");return 1;}
  fclose(f); return 0;
}

// LU slogdet for 37x37, A row-major modified in place
static double slogdet37(double*A,int n,int*sign){
  double logabs=0; *sign=1;
  for(int c=0;c<n;c++){
    int piv=c; double best=fabs(A[c*n+c]);
    for(int r=c+1;r<n;r++){double v=fabs(A[r*n+c]); if(v>best){best=v;piv=r;}}
    if(best==0){*sign=0;return -1e100;}
    if(piv!=c){for(int j=0;j<n;j++){double t=A[c*n+j];A[c*n+j]=A[piv*n+j];A[piv*n+j]=t;} *sign=-*sign;}
    double d=A[c*n+c]; if(d<0)*sign=-*sign; logabs+=log(fabs(d));
    for(int r=c+1;r<n;r++){
      double f=A[r*n+c]/d; if(f==0)continue;
      for(int j=c;j<n;j++) A[r*n+j]-=f*A[c*n+j];
    }
  }
  return logabs;
}

static void u_coeffs(const double*free_,double gamma,double Lc,double*C){
  C[0]=free_[0];
  C[1]=(3*Lc*Lc*free_[0]-gamma)/(Lc*Lc*Lc);
  for(int i=1;i<8;i++) C[i+1]=free_[i];
}
static double horner_cut(double r,const double*C,int nc,double Lc){
  if(r>=Lc) return 0;
  double v=C[nc-1];
  for(int l=nc-2;l>=0;l--) v=v*r+C[l];
  double d=r-Lc; return d*d*d*v;
}


// ---- cubic Hermite spline tables for pair functions ----
#define TAB_N 6001
#define TAB_H 0.1
static double tab_wmix[10][TAB_N], tab_wmix_d[10][TAB_N];
static double tab_img[241], tab_img_d[241];
static double tab_amp[TAB_N], tab_amp_d[TAB_N];
// tri g_a(t), t in [0,0.5], step 0.001
#define GTAB_N 501
static double tab_g[6][GTAB_N], tab_g_d[6][GTAB_N];
static int tables_done=0;
static double wmix_basis(int j,double dist){
  double ref=erf(dist/(4*sqrt(TAU)));
  return WP[j]*TAU*(erf(dist/(4*sqrt(WP[j]*TAU)))-ref)/dist;
}
static double amp_basis(double dist){
  double sep=dist/Lbox; double alpha_amp=Lbox/(4*sqrt(TAU));
  return (erfc(3.5*sep)-erfc(alpha_amp*sep))/sep;
}
static void build_tables(void){
  if(tables_done) return; tables_done=1;
  for(int j=0;j<10;j++)for(int i=0;i<TAB_N;i++){
    double d=0.5+i*TAB_H; tab_wmix[j][i]=wmix_basis(j,d);
    double h=0.01; tab_wmix_d[j][i]=(wmix_basis(j,d+h)-wmix_basis(j,d-h))/(2*h);
  }
  for(int i=0;i<TAB_N;i++){
    double d=0.5+i*TAB_H; tab_amp[i]=amp_basis(d);
    double h=0.01; tab_amp_d[i]=(amp_basis(d+h)-amp_basis(d-h))/(2*h);
  }
  for(int i=0;i<241;i++){double r=0.4+i*0.005;tab_img[i]=erfc(3.5*r)/r;
    double h=0.001;tab_img_d[i]=(erfc(3.5*(r+h))/(r+h)-erfc(3.5*(r-h))/(r-h))/(2*h);}
  for(int b=0;b<6;b++){
    double aa=4*M_PI*M_PI*(N/26.0)*BETA[b];
    for(int i=0;i<GTAB_N;i++){
      double t=i*0.001; tab_g[b][i]=exp(-aa*t*t); tab_g_d[b][i]=-2*aa*t*tab_g[b][i];
    }
  }
}
static inline double quad(const double*tab,double x,double x0,double invh,int n){
  double u=(x-x0)*invh; int i=(int)u; if(i<0)i=0; if(i>n-3)i=n-3;
  double t=u-i; if(t<0)t=0; if(t>2)t=2;
  double y0=tab[i],y1=tab[i+1],y2=tab[i+2];
  return y0+t*(y1-y0)+0.5*t*(t-1)*(y2-2*y1+y0);
}
static inline double hermite(const double*tab,const double*tabd,double x,double x0,double h,int n){
  double u=(x-x0)/h; int i=(int)floor(u);
  if(i<0)i=0; if(i>n-2)i=n-2;
  double t=u-i; if(t<0)t=0; if(t>1)t=1;
  double t2=t*t,t3=t2*t;
  return (2*t3-3*t2+1)*tab[i]+(t3-2*t2+t)*h*tabd[i]+(-2*t3+3*t2)*tab[i+1]+(t3-t2)*h*tabd[i+1];
}

// log|psi| at positions r[N][2] bohr; also sign if requested
static double logpsi(const Params*p,const double*r,int*sign_out,double*Oout){
  if(Oout)memset(Oout,0,NPARAM*sizeof(double));
  const double*up=p->th; const double*ua=p->th+8;
  const double*ep=p->th+16; const double*ea=p->th+24;
  const double*pw=p->th+32; const double*ps=p->th+40;
  const double*wmix=p->th+48; const double*tri=p->th+58;
  double layer0=p->th[136], layer2=p->th[137+0]; // careful: 58+78=136 layer0,137 layer2? NPARAM=139? 58+78=136, +2=138
  layer2=p->th[137];
  double Lc=p->cutoff;
  double Cup[9],Cua[9]; u_coeffs(up,1.0/3,Lc,Cup); u_coeffs(ua,1.0,Lc,Cua);
  build_tables();
  // complex powers powX[i][a]=exp(2pi i a x_i/L), a=0..32; powY[i][b+32], b=-32..32
  static _Thread_local double powX[N][33][2], powY[N][65][2];
  for(int i=0;i<N;i++){
    double co,si; sincos(2*M_PI*r[2*i]/Lbox,&si,&co);
    powX[i][0][0]=1;powX[i][0][1]=0;
    for(int a=1;a<33;a++){powX[i][a][0]=powX[i][a-1][0]*co-powX[i][a-1][1]*si;powX[i][a][1]=powX[i][a-1][0]*si+powX[i][a-1][1]*co;}
    sincos(2*M_PI*r[2*i+1]/Lbox,&si,&co);
    powY[i][32][0]=1;powY[i][32][1]=0;
    for(int b=1;b<33;b++){powY[i][32+b][0]=powY[i][32+b-1][0]*co-powY[i][32+b-1][1]*si;powY[i][32+b][1]=powY[i][32+b-1][0]*si+powY[i][32+b-1][1]*co;
                          powY[i][32-b][0]=powY[i][32+b][0];powY[i][32-b][1]=-powY[i][32+b][1];}
  }
  double J=0;
  double F[N][2]; memset(F,0,sizeof F);
  // tri neighbour vectors V[N][12][2]
  static _Thread_local double V[N][12][2];
  memset(V,0,sizeof V);
  double W=0;
  double alpha_amp=Lbox/(4*sqrt(TAU));
  double amp_real=0;
  for(int i=0;i<N;i++)for(int k=i+1;k<N;k++){
    double dx=r[2*i]-r[2*k], dy=r[2*i+1]-r[2*k+1];
    dx-=Lbox*round(dx/Lbox); dy-=Lbox*round(dy/Lbox);
    double dist=sqrt(dx*dx+dy*dy);
    int same=((i<NU)==(k<NU));
    J+=horner_cut(dist,same?Cup:Cua,9,Lc);
    if(Oout && dist<Lc){
      double d3=(dist-Lc)*(dist-Lc)*(dist-Lc);
      double*O=Oout+(same?0:8);
      O[0]+=d3*(1+3*dist/Lc);
      double rp=dist*dist;
      for(int l=1;l<8;l++){O[l]+=d3*rp;rp*=dist;}
    }
    double ev=horner_cut(dist,same?ep:ea,8,Lc);
    F[i][0]+=ev*dx; F[i][1]+=ev*dy; F[k][0]-=ev*dx; F[k][1]-=ev*dy;
    // wmix via spline basis tables
    for(int j=0;j<10;j++){
      double basis=quad(tab_wmix[j],dist,0.5,10.0,TAB_N);
      W-=wmix[j]*basis;
      if(Oout)Oout[48+j]-=basis;
    }
    double sx=dx/Lbox, sy=dy/Lbox;
    amp_real+=quad(tab_amp,dist,0.5,10.0,TAB_N);
    {
      double sx=dx/Lbox, sy=dy/Lbox;
      for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
        if(!a&&!b)continue;
        double rx=sx+a, ry=sy+b;
        if(fabs(rx)>1.2||fabs(ry)>1.2)continue;
        double rim=sqrt(rx*rx+ry*ry);
        if(rim<1.6)amp_real+=quad(tab_img,rim,0.4,200.0,241);
      }
    }
    // tri channels
    double d0=sx,d1=sy;
    double e0=d0-(d0>0?1:-1), e1=d1-(d1>0?1:-1);
    for(int b=0;b<6;b++){
      double aa=4*M_PI*M_PI*(N/26.0)*BETA[b];
      double cut=sqrt(30.0/aa);
      if(fmin(fabs(d0),fabs(e0))>cut || fmin(fabs(d1),fabs(e1))>cut) continue;
      double g0=quad(tab_g[b],fabs(d0),0,1000.0,GTAB_N);
      double g0e=quad(tab_g[b],fabs(e0),0,1000.0,GTAB_N);
      double g1=quad(tab_g[b],fabs(d1),0,1000.0,GTAB_N);
      double g1e=quad(tab_g[b],fabs(e1),0,1000.0,GTAB_N);
      double ex=(Lbox/RS)*(d0*g0+e0*g0e)*(g1+g1e);
      double ey=(Lbox/RS)*(d1*g1+e1*g1e)*(g0+g0e);
      int ch=b*2+(same?0:1);
      V[i][ch][0]+=ex; V[i][ch][1]+=ey;
      V[k][ch][0]-=ex; V[k][ch][1]-=ey;
    }
  }
  // plane-wave Jastrow shells
  for(int s=0;s<8;s++){
    const double*G=GSHELLS[s]; int ng=GSHELLN[s];
    double ca=0,cs=0;
    for(int g=0;g<ng;g++){
      int mx=(int)lround(G[2*g]*Lbox/(2*M_PI)), my=(int)lround(G[2*g+1]*Lbox/(2*M_PI));
      double sco=0,ssi=0,tco=0,tsi=0;
      for(int i=0;i<N;i++){
        double axr,axi;
        if(mx>=0){axr=powX[i][mx][0];axi=powX[i][mx][1];}else{axr=powX[i][-mx][0];axi=-powX[i][-mx][1];}
        double byr=powY[i][my+32][0], byi=powY[i][my+32][1];
        double co=axr*byr-axi*byi, si=axr*byi+axi*byr;
        sco+=co; ssi+=si; double sz=(i<NU)?1:-1; tco+=sz*co; tsi+=sz*si;
      }
      ca+=sco*sco+ssi*ssi; cs+=tco*tco+tsi*tsi;
    }
    J+=pw[s]*0.5*(ca-N*ng)+ps[s]*0.5*(cs-N*ng);
    if(Oout){Oout[32+s]=0.5*(ca-N*ng);Oout[40+s]=0.5*(cs-N*ng);}
  }
  // backflow displacement cost
  double y[N][2];
  for(int i=0;i<N;i++){
    y[i][0]=r[2*i]+F[i][0]; y[i][1]=r[2*i+1]+F[i][1];
    double w=0.5*p->w0*(F[i][0]*F[i][0]+F[i][1]*F[i][1]);
    double tail=w>4?w-4:0;
    J+=w-tail+tail/sqrt(1+(tail/4)*(tail/4));
  }
  int sign=1; double logabs=J;
  static _Thread_local double powXy[N][4][2], powYy[N][7][2];
  for(int i=0;i<N;i++){
    double co,si; sincos(2*M_PI*y[i][0]/Lbox,&si,&co);
    powXy[i][0][0]=1;powXy[i][0][1]=0;
    for(int a=1;a<4;a++){powXy[i][a][0]=powXy[i][a-1][0]*co-powXy[i][a-1][1]*si;powXy[i][a][1]=powXy[i][a-1][0]*si+powXy[i][a-1][1]*co;}
    sincos(2*M_PI*y[i][1]/Lbox,&si,&co);
    powYy[i][3][0]=1;powYy[i][3][1]=0;
    for(int b=1;b<4;b++){powYy[i][3+b][0]=powYy[i][3+b-1][0]*co-powYy[i][3+b-1][1]*si;powYy[i][3+b][1]=powYy[i][3+b-1][0]*si+powYy[i][3+b-1][1]*co;
                        powYy[i][3-b][0]=powYy[i][3+b][0];powYy[i][3-b][1]=-powYy[i][3+b][1];}
  }
  for(int spin=0;spin<2;spin++){
    static _Thread_local double A[37*37];
    for(int i=0;i<NU;i++){
      int e=spin*NU+i;
      A[i*37+0]=1;
      for(int j=0;j<NKHALF;j++){
        int mx=(int)lround(KHALF[j][0]*Lbox/(2*M_PI)), my=(int)lround(KHALF[j][1]*Lbox/(2*M_PI));
        double axr=powXy[e][mx][0], axi=powXy[e][mx][1];
        double byr=powYy[e][my+3][0], byi=powYy[e][my+3][1];
        A[i*37+1+j]=axr*byr-axi*byi; A[i*37+1+NKHALF+j]=axr*byi+axi*byr;
      }
    }
    int s; double l=slogdet37(A,37,&s); sign*=s; logabs+=l;
  }
  // wavelength modes
  double wave=0;
  for(int m=0;m<NMODE_USE;m++){
    int a=(int)VMODE[m][0], b=(int)VMODE[m][1]+32;
    double sco=0,ssi=0;
    for(int i=0;i<N;i++){
      sco+=powX[i][a][0]*powY[i][b][0]-powX[i][a][1]*powY[i][b][1];
      ssi+=powX[i][a][0]*powY[i][b][1]+powX[i][a][1]*powY[i][b][0];
    }
    wave+=(WGT[m]-(1-p->prof)*CUTW[m])*(sco*sco+ssi*ssi-N);
  }
  // amplitude modes
  double ampm=0;
  for(int m=0;m<NAMPMODE_USE;m++){
    int a=(int)AMPMODE[m][0], b=(int)AMPMODE[m][1]+32;
    double sco=0,ssi=0;
    for(int i=0;i<N;i++){
      sco+=powX[i][a][0]*powY[i][b][0]-powX[i][a][1]*powY[i][b][1];
      ssi+=powX[i][a][0]*powY[i][b][1]+powX[i][a][1]*powY[i][b][0];
    }
    ampm+=AMPW[m]*(sco*sco+ssi*ssi-N);
  }
  double P=-TAU*(amp_real+ampm)/Lbox;
  // tri term
  double tri_sum=0;
  for(int i=0;i<N;i++){
    double U[12][2];
    for(int c=0;c<12;c++){
      double n2=V[i][c][0]*V[i][c][0]+V[i][c][1]*V[i][c][1];
      double den=sqrt(1+n2/4);
      U[c][0]=V[i][c][0]/den; U[c][1]=V[i][c][1]/den;
    }
    double w=0; int idx=0;
    double Gv[78];
    for(int a=0;a<12;a++)for(int b=a;b<12;b++){
      Gv[idx]=U[a][0]*U[b][0]+U[a][1]*U[b][1];
      w+=tri[idx++]*Gv[idx-1];
    }
    double th=tanh(w/p->tcap);
    tri_sum+=p->tcap*th;
    if(Oout){double sech2=1-th*th;for(int kk=0;kk<78;kk++)Oout[58+kk]+=sech2*Gv[kk];}
  }
  logabs+=W+layer2*wave+layer0*P+tri_sum;
  if(Oout){Oout[136]=P;Oout[137]=wave;}
  if(sign_out)*sign_out=sign;
  return logabs;
}

// Ewald potential (alpha=7/L; audit: alpha-invariant, see log)
static double potential(const double*r){
  double alpha=7.0/Lbox; double A=Lbox*Lbox;
  double real=0;
  for(int i=0;i<N;i++)for(int k=i+1;k<N;k++){
    double dx=r[2*i]-r[2*k], dy=r[2*i+1]-r[2*k+1];
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
      double dist=sqrt((dx+a*Lbox)*(dx+a*Lbox)+(dy+b*Lbox)*(dy+b*Lbox));
      real+=erfc(alpha*dist)/dist;
    }
  }
  static _Thread_local double powX[N][13][2], powY[N][25][2];
  for(int i=0;i<N;i++){
    double co,si; sincos(2*M_PI*r[2*i]/Lbox,&si,&co);
    powX[i][0][0]=1;powX[i][0][1]=0;
    for(int a=1;a<13;a++){powX[i][a][0]=powX[i][a-1][0]*co-powX[i][a-1][1]*si;powX[i][a][1]=powX[i][a-1][0]*si+powX[i][a-1][1]*co;}
    sincos(2*M_PI*r[2*i+1]/Lbox,&si,&co);
    powY[i][12][0]=1;powY[i][12][1]=0;
    for(int b=1;b<13;b++){powY[i][12+b][0]=powY[i][12+b-1][0]*co-powY[i][12+b-1][1]*si;powY[i][12+b][1]=powY[i][12+b-1][0]*si+powY[i][12+b-1][1]*co;
                          powY[i][12-b][0]=powY[i][12+b][0];powY[i][12-b][1]=-powY[i][12+b][1];}
  }
  double rec=0;
  for(int mx=-12;mx<=12;mx++)for(int my=-12;my<=12;my++){
    if(!mx&&!my)continue;
    double gn=2*M_PI*sqrt((double)(mx*mx+my*my))/Lbox;
    double w=erfc(gn/(2*alpha))/gn;
    if(w<1e-14)continue;
    double sco=0,ssi=0;
    for(int i=0;i<N;i++){
      double axr,axi;
      if(mx>=0){axr=powX[i][mx][0];axi=powX[i][mx][1];}else{axr=powX[i][-mx][0];axi=-powX[i][-mx][1];}
      double byr=powY[i][my+12][0], byi=powY[i][my+12][1];
      sco+=axr*byr-axi*byi; ssi+=axr*byi+axi*byr;
    }
    rec+=(M_PI/A)*w*(sco*sco+ssi*ssi-N);
  }
  double cst=-sqrt(M_PI)*N*(N-1)/(A*alpha);
  // Madelung self term 0.5*N*xi, xi*L=-3.9002649 for square cell (alpha-invariant; audit in log)
  double xi=-3.900264920001949/Lbox;
  return real+rec+cst+0.5*N*xi;
}

// ---- exact forward map, radial term, logdet, sampler, eval (Muse, own code) ----
static const double SPEED[6]={0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325};
// pair field f(s), s fractional separation wrapped to [-.5,.5]; also f'(s) if fp!=NULL (2x2 row-major)
static void pair_field(double sx,double sy,double*f,double*fp){
  double ex=sx-(sx>0?1:-1), ey=sy-(sy>0?1:-1);
  double fx=0,fy=0,a00=0,a01=0,a10=0,a11=0;
  double rate=N/26.0;
  for(int b=0;b<6;b++){
    double aa=4*M_PI*M_PI*rate*BETA[b];
    double cut=sqrt(30.0/aa);
    if(fmin(fabs(sx),fabs(ex))>cut || fmin(fabs(sy),fabs(ey))>cut) continue;
    double gx=quad(tab_g[b],fabs(sx),0,1000.0,GTAB_N), gxe=quad(tab_g[b],fabs(ex),0,1000.0,GTAB_N), gy=quad(tab_g[b],fabs(sy),0,1000.0,GTAB_N), gye=quad(tab_g[b],fabs(ey),0,1000.0,GTAB_N);
    double Ax=sx*gx+ex*gxe, Ay=sy*gy+ey*gye, Bx=gx+gxe, By=gy+gye;
    double c=SPEED[b];
    fx+=c*Ax*By; fy+=c*Ay*Bx;
    if(fp){
      double Axp=Bx-2*aa*(sx*sx*gx+ex*ex*gxe), Ayp=By-2*aa*(sy*sy*gy+ey*ey*gye);
      double Bxp=-2*aa*Ax, Byp=-2*aa*Ay;
      a00+=c*Axp*By; a01+=c*Ax*Byp; a10+=c*Ay*Bxp; a11+=c*Ayp*Bx;
    }
  }
  double c0=-M_PI/156.0;
  f[0]=c0*fx; f[1]=c0*fy;
  if(fp){fp[0]=c0*a00;fp[1]=c0*a01;fp[2]=c0*a10;fp[3]=c0*a11;}
}
// D(q) fractional, q flat 2N in [0,1)
static void field_D(const double*q,double*out){
  memset(out,0,2*N*sizeof(double));
  for(int i=0;i<N;i++)for(int k=i+1;k<N;k++){
    double sx=q[2*i]-q[2*k], sy=q[2*i+1]-q[2*k+1];
    sx-=round(sx); sy-=round(sy);
    double f[2]; pair_field(sx,sy,f,NULL);
    out[2*i]+=f[0]; out[2*i+1]+=f[1]; out[2*k]-=f[0]; out[2*k+1]-=f[1];
  }
}
// forward: x bohr pre-transport -> y bohr; also logdet series2 and (optionally) DF matrix 148x148
static double forward_map(const double*x,double*y,double*DF,int want_ld){
  int want_jac=(DF!=NULL)||want_ld;
  double z[2*N], dz[2*N];
  for(int i=0;i<2*N;i++)z[i]=x[i]/Lbox;
  double ld=0;
  double *Mcur=NULL,*Mnext=NULL;
  if(DF){Mcur=malloc(148*148*8);Mnext=malloc(148*148*8);
    for(int i=0;i<148;i++)for(int j=0;j<148;j++)Mcur[i*148+j]=(i==j)?1:0;}
  for(int step=0;step<8;step++){
    static _Thread_local double Jmat[148*148];
    if(want_jac){
    double Fi[N][4]; memset(Fi,0,sizeof Fi);
    double trJ2pair=0;
    if(DF)memset(Jmat,0,sizeof Jmat);
    for(int i=0;i<N;i++)for(int k=i+1;k<N;k++){
      double sx=z[2*i]-z[2*k], sy=z[2*i+1]-z[2*k+1];
      sx-=round(sx); sy-=round(sy);
      double f[2],fp[4],fm[4];
      pair_field(sx,sy,f,fp);
      pair_field(-sx,-sy,f,fm);
      for(int a=0;a<4;a++){Fi[i][a]+=fp[a];Fi[k][a]+=fm[a];}
      // tr(f'(s) f'(-s))
      trJ2pair+=2*(fp[0]*fm[0]+fp[1]*fm[2]+fp[2]*fm[1]+fp[3]*fm[3]);
      if(DF){
        // J_ik=-fp, J_ki=-fm ; diagonal blocks added later
        Jmat[(2*i)*148+2*k]-=fp[0]; Jmat[(2*i)*148+2*k+1]-=fp[1];
        Jmat[(2*i+1)*148+2*k]-=fp[2]; Jmat[(2*i+1)*148+2*k+1]-=fp[3];
        Jmat[(2*k)*148+2*i]-=fm[0]; Jmat[(2*k)*148+2*i+1]-=fm[1];
        Jmat[(2*k+1)*148+2*i]-=fm[2]; Jmat[(2*k+1)*148+2*i+1]-=fm[3];
      }
    }
    double trJ=0,trJ2=trJ2pair;
    for(int i=0;i<N;i++){
      trJ+=Fi[i][0]+Fi[i][3];
      trJ2+=Fi[i][0]*Fi[i][0]+Fi[i][1]*Fi[i][2]+Fi[i][2]*Fi[i][1]+Fi[i][3]*Fi[i][3];
      if(DF){
        Jmat[(2*i)*148+2*i]+=Fi[i][0]; Jmat[(2*i)*148+2*i+1]+=Fi[i][1];
        Jmat[(2*i+1)*148+2*i]+=Fi[i][2]; Jmat[(2*i+1)*148+2*i+1]+=Fi[i][3];
      }
    }
    ld+=trJ/8.0-trJ2/128.0;
    }

    if(DF){
      // Mnext=(I+J/8) Mcur
      for(int i=0;i<148;i++)for(int j=0;j<148;j++){
        double s=Mcur[i*148+j];
        double acc=0;
        for(int m=0;m<148;m++)acc+=Jmat[i*148+m]*Mcur[m*148+j];
        Mnext[i*148+j]=s+acc/8.0;
      }
      double*tmp=Mcur;Mcur=Mnext;Mnext=tmp;
    }
    field_D(z,dz);
    for(int i=0;i<2*N;i++)z[i]+=dz[i]/8.0;
  }
  for(int i=0;i<2*N;i++)y[i]=z[i]*Lbox;
  if(DF){memcpy(DF,Mcur,148*148*8);free(Mcur);free(Mnext);}
  return ld;
}
static double radial_term(const double*r){
  double s=0;
  for(int i=0;i<N;i++)for(int k=i+1;k<N;k++){
    double dx=r[2*i]-r[2*k], dy=r[2*i+1]-r[2*k+1];
    double qx=Lbox/M_PI*sin(M_PI*dx/Lbox), qy=Lbox/M_PI*sin(M_PI*dy/Lbox);
    double d=sqrt(qx*qx+qy*qy);
    double gamma=((i<NU)==(k<NU))?1.0/3.0:1.0;
    double t=4*d/RS;
    s+=gamma*d*exp(-t*t);
  }
  return s;
}
// F(x)=log|psi(y(x))| ; yout optional
static double F_eval(const Params*p,const double*x,double*yout,int*sign_out){
  double y[2*N];
  forward_map(x,y,NULL,0);
  if(yout)memcpy(yout,y,sizeof y);
  return logpsi(p,x,sign_out,NULL)-radial_term(x)+radial_term(y);
}
static uint64_t rng_state;
static uint64_t rng_next(void){uint64_t z=(rng_state+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static double rng_uniform(void){return (rng_next()>>11)*(1.0/9007199254740992.0);}
static double rng_gauss(void){
  double u1=rng_uniform()+1e-300,u2=rng_uniform();
  return sqrt(-2*log(u1))*cos(2*M_PI*u2);
}
// invert 148x148 via Gauss-Jordan with partial pivot; A modified, inv out
static int invert148(double*A,double*inv){
  int n=148;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)inv[i*n+j]=(i==j)?1:0;
  for(int c=0;c<n;c++){
    int piv=c;double best=fabs(A[c*n+c]);
    for(int r=c+1;r<n;r++){double v=fabs(A[r*n+c]);if(v>best){best=v;piv=r;}}
    if(best==0)return 1;
    if(piv!=c)for(int j=0;j<n;j++){
      double t=A[c*n+j];A[c*n+j]=A[piv*n+j];A[piv*n+j]=t;
      t=inv[c*n+j];inv[c*n+j]=inv[piv*n+j];inv[piv*n+j]=t;}
    double d=A[c*n+c];
    for(int j=0;j<n;j++){A[c*n+j]/=d;inv[c*n+j]/=d;}
    for(int r=0;r<n;r++){
      if(r==c)continue;
      double f=A[r*n+c]; if(f==0)continue;
      for(int j=0;j<n;j++){A[r*n+j]-=f*A[c*n+j];inv[r*n+j]-=f*inv[c*n+j];}
    }
  }
  return 0;
}
// local energy at pre-transport x (bohr), FD step h along rows of A=DF^{-1}
static double local_energy_F(const Params*p,double*x,double h,double*Fout,double*ldout){
  double y[2*N]; double *DF=malloc(148*148*8),*A=malloc(148*148*8),*DFc=malloc(148*148*8);
  double ld=forward_map(x,y,DF,1);
  memcpy(DFc,DF,148*148*8);
  invert148(DFc,A);
  double F0=logpsi(p,x,NULL,NULL)-radial_term(x)+radial_term(y);
  if(Fout)*Fout=F0; if(ldout)*ldout=ld;
  double lap=0; double dvec[148]; double Sp[148],Sm[148];
  // first pass: FD along b_i (rows of A), store S values needing g_y later: store Yp,Ym? store d_i and lap_F and Y diffs
  static _Thread_local double Yp[148][148],Ym[148][148];
  double lapF=0;
  for(int i=0;i<148;i++){
    double xp[148],xm[148];
    for(int j=0;j<148;j++){xp[j]=x[j]+h*A[i*148+j];xm[j]=x[j]-h*A[i*148+j];}
    double Fp=F_eval(p,xp,Yp[i],NULL);
    double Fm=F_eval(p,xm,Ym[i],NULL);
    lapF+=(Fp-2*F0+Fm)/(h*h);
    dvec[i]=(Fp-Fm)/(2*h); // b_i . grad_x F
  }
  // grad_x = DF * dvec? d=A g_x => g_x=DF d ; g_y=A^T g_x
  double gx[148],gy[148];
  for(int i=0;i<148;i++){double s=0;for(int j=0;j<148;j++)s+=DF[i*148+j]*dvec[j];gx[i]=s;}
  for(int i=0;i<148;i++){double s=0;for(int j=0;j<148;j++)s+=A[j*148+i]*gx[j];gy[i]=s;}
  double lapS=0;
  double S0=0; for(int j=0;j<148;j++)S0+=gy[j]*y[j];
  for(int i=0;i<148;i++){
    double sp=0,sm=0;
    for(int j=0;j<148;j++){sp+=gy[j]*Yp[i][j];sm+=gy[j]*Ym[i][j];}
    lapS+=(sp-2*S0+sm)/(h*h);
  }
  double g2=0; for(int i=0;i<148;i++)g2+=gy[i]*gy[i];
  lap=lapF-lapS;
  double E=-0.5*(lap+g2)+potential(y);
  if(getenv("ELOC_DEBUG"))fprintf(stderr,"lapF %.6f lapS %.6f g2 %.6f pot %.6f E/e uHa %.2f F %.4f ld %.4f\n",lapF,lapS,g2,potential(y),E/74*1e6,F0,ld);
  free(DF);free(A);free(DFc);
  return E;
}
int main(int argc,char**argv){
  Lbox=RS*sqrt(M_PI*N); build_tables();
  const char*nm=getenv("NMODE_USE"); if(nm)NMODE_USE=atoi(nm);
  const char*na=getenv("NAMPMODE_USE"); if(na)NAMPMODE_USE=atoi(na);
  if(argc<2){fprintf(stderr,"usage: kernel20 sample|eval|logpsi|check ...\n");return 1;}
  if(!strcmp(argv[1],"logpsi")){
    // logpsi params X.bin : X pre-transport bohr; print sign F logdet_series
    Params p; if(load_params(argv[2],&p))return 1;
    FILE*f=fopen(argv[3],"rb"); int32_t nc; if(fread(&nc,4,1,f)!=1)return 1;
    double*x=malloc((size_t)nc*2*N*8); if(fread(x,8,(size_t)nc*2*N,f)!=(size_t)nc*2*N)return 1; fclose(f);
    for(int c=0;c<nc;c++){
      double y[2*N]; int s; double ld=forward_map(x+(size_t)c*2*N,y,NULL,1);
      double F=logpsi(&p,x+(size_t)c*2*N,&s,NULL)-radial_term(x+(size_t)c*2*N)+radial_term(y);
      printf("%d %.12f %.12f\n",s,F,ld);
    }
    return 0;
  }
  if(!strcmp(argv[1],"sample")){
    // sample params seed nchains burn steps thin sigma start outX.bin [startX.bin]
    // delayed acceptance: stage1 2F, stage2 logdet ratio (series2)
    Params p; if(load_params(argv[2],&p))return 1;
    uint64_t seed=strtoull(argv[3],NULL,10);
    int nch=atoi(argv[4]), burn=atoi(argv[5]), steps=atoi(argv[6]), thin=atoi(argv[7]);
    double sigma=atof(argv[8]); const char*start=argv[9]; const char*out=argv[10];
    double*startX=NULL;
    if(argc>11){FILE*f=fopen(argv[11],"rb");int32_t nc;if(fread(&nc,4,1,f)!=1)return 1;
      startX=malloc((size_t)nc*2*N*8);if(fread(startX,8,(size_t)nc*2*N,f)!=(size_t)nc*2*N)return 1;fclose(f);
      if(nc<nch){fprintf(stderr,"startX too few\n");return 1;}}
    int nrec=steps/thin;
    double*rec=malloc((size_t)nch*nrec*2*N*8);
    long long acc1=0,acc2=0,tot=0;
    #pragma omp parallel reduction(+:acc1,acc2,tot)
    {
      #pragma omp for schedule(dynamic)
      for(int c=0;c<nch;c++){
        rng_state=seed+0x1234567ULL*c+1;
        double x[2*N],xn[2*N];
        if(startX){memcpy(x,startX+(size_t)c*2*N,sizeof x);}
        else if(!strcmp(start,"grid")){
          int nx=9,idx=0;
          for(int iy=0;iy<9&&idx<N;iy++)for(int ix=0;ix<nx&&idx<N;ix++){
            x[2*idx]=Lbox*(ix+0.5*(iy%2))/nx+rng_gauss()*2;
            x[2*idx+1]=Lbox*(iy+0.5)/9+rng_gauss()*2; idx++;
          }
          for(int i=N-1;i>0;i--){int j=(int)(rng_uniform()*(i+1));
            double t0=x[2*i],t1=x[2*i+1];x[2*i]=x[2*j];x[2*i+1]=x[2*j+1];x[2*j]=t0;x[2*j+1]=t1;}
        }else if(!strcmp(start,"cluster")){
          // crowded start: first 12 electrons in tight cluster, rest uniform
          for(int i=0;i<2*N;i++)x[i]=rng_uniform()*Lbox;
          for(int i=0;i<12;i++){x[2*i]=Lbox/2+rng_gauss()*0.5;x[2*i+1]=Lbox/2+rng_gauss()*0.5;}
        }else{
          for(int i=0;i<2*N;i++)x[i]=rng_uniform()*Lbox;
        }
        double y[2*N]; double ld=forward_map(x,y,NULL,1);
        double F=logpsi(&p,x,NULL,NULL)-radial_term(x)+radial_term(y);
        int ri=0;
        for(int st=0;st<burn+steps;st++){
          for(int i=0;i<2*N;i++){xn[i]=x[i]+sigma*rng_gauss();xn[i]-=Lbox*floor(xn[i]/Lbox);}
          double yn[2*N];
          double Fn=F_eval(&p,xn,yn,NULL);
          tot++;
          if(log(rng_uniform())<2*(Fn-F)){
            acc1++;
            double ldn=forward_map(xn,yn,NULL,1);
            if(log(rng_uniform())<ldn-ld){
              acc2++; memcpy(x,xn,sizeof x); F=Fn; ld=ldn;
            }
          }
          if(st>=burn && (st-burn+1)%thin==0){
            memcpy(rec+((size_t)c*nrec+ri)*2*N,x,sizeof x); ri++;
          }
        }
        fprintf(stderr,"chain %d done F %.4f\n",c,F);
      }
    }
    fprintf(stderr,"accept stage1 %.4f stage2|1 %.4f overall %.4f\n",
      (double)acc1/tot, acc1?(double)acc2/acc1:0,(double)acc2/tot);
    FILE*f=fopen(out,"wb"); int32_t nc=nch*nrec; fwrite(&nc,4,1,f);
    fwrite(rec,8,(size_t)nc*2*N,f); fclose(f);
    return 0;
  }
  if(!strcmp(argv[1],"eval")){
    // eval params X.bin outEval.bin h do_O [scale.txt]
    // rows: E_L(total Ha), F, logdet, O_scaled[138] (FD on logpsi_q)
    Params p; if(load_params(argv[2],&p))return 1;
    FILE*f=fopen(argv[3],"rb"); int32_t nc; if(fread(&nc,4,1,f)!=1)return 1;
    double*x=malloc((size_t)nc*2*N*8); if(fread(x,8,(size_t)nc*2*N,f)!=(size_t)nc*2*N)return 1; fclose(f);
    double h=atof(argv[5]); int do_O=atoi(argv[6]);
    double scale[NPARAM]; for(int i=0;i<NPARAM;i++)scale[i]=1;
    if(argc>7){FILE*sf=fopen(argv[7],"r");for(int i=0;i<NPARAM;i++)if(fscanf(sf,"%lf",&scale[i])!=1)return 1;fclose(sf);}
    int ncol=3+(do_O?NPARAM:0);
    double*out=malloc((size_t)nc*ncol*8);
    #pragma omp parallel for schedule(dynamic)
    for(int c=0;c<nc;c++){
      double*r=x+(size_t)c*2*N;
      double F,ld;
      out[(size_t)c*ncol]=local_energy_F(&p,r,h,&F,&ld);
      out[(size_t)c*ncol+1]=F;
      out[(size_t)c*ncol+2]=ld;
      if(do_O){
        double Oraw[NPARAM];
        logpsi(&p,r,NULL,Oraw);
        for(int i=16;i<32;i++){
          Params pp=p,pm=p; double d=1e-4*scale[i];
          pp.th[i]+=d; pm.th[i]-=d;
          Oraw[i]=(logpsi(&pp,r,NULL,NULL)-logpsi(&pm,r,NULL,NULL))/(2*d);
        }
        for(int i=0;i<NPARAM;i++)out[(size_t)c*ncol+3+i]=Oraw[i]*scale[i];
      }
      if(c%64==0)fprintf(stderr,"eval %d/%d\n",c,nc);
    }
    FILE*o=fopen(argv[4],"wb"); fwrite(&nc,4,1,o); int32_t ncol32=ncol; fwrite(&ncol32,4,1,o);
    fwrite(out,8,(size_t)nc*ncol,o); fclose(o);
    return 0;
  }
  fprintf(stderr,"unknown mode\n"); return 1;
}
