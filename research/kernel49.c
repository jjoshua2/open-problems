/* Own evaluator/sampler for HEG2D square_57_P_57_0_30 refit (Muse, Muse Spark 1.3).
   State equations as in state_entry.py. Modes:
     sample params.txt seed chains warmup perchain thin step initmode outfile [initfile]
       initmode: uniform | cluster | squeeze | file
       outfile binary: header int64 [chains, perchain, 114], then X chain-major float64,
                       then logabs (chains*perchain), then accept rate per chain
     eval params.txt infile outfile
       infile binary as above (X part); outfile binary: header [nsamp, 52],
       rows: eloc, logabs, sign, O[49]
     ewald infile outfile   (V_ewald per config)
   params.txt: 49 theta (u_par8 eta_par8 p8 c3_25) then cap, whitespace separated.
*/
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

#define N 57
#define RS 75.0
static double Lbox, Lc;
static double khalf[28][2];
static double Gpw[44][2]; static int Gpw_shell[44]; static double Gpw_g2[44]; static int nGpw;
static const int MS[5]={1,2,3,4,6};
static const double WS[5]={0.8,1.2,2.0,3.0,4.5};

static void init_consts(void){
  Lbox=sqrt(N*M_PI)*RS; Lc=Lbox/2;
  int idx=0;
  for(int a=-9;a<=9;a++)for(int b=-9;b<=9;b++){
    int e=a*a+b*b; if(e>17||e==0) continue;
    if(a>0||(a==0&&b>0)){ khalf[idx][0]=a*2*M_PI/Lbox; khalf[idx][1]=b*2*M_PI/Lbox; idx++; }
  }
  if(idx!=28){fprintf(stderr,"khalf %d\n",idx);exit(1);}
  int shells[8]={1,2,4,5,8,9,10,13}; nGpw=0;
  for(int s=0;s<8;s++)for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)if(a*a+b*b==shells[s]){
    Gpw[nGpw][0]=a*2*M_PI/Lbox; Gpw[nGpw][1]=b*2*M_PI/Lbox;
    Gpw_shell[nGpw]=s; Gpw_g2[nGpw]=(a*a+b*b)*pow(2*M_PI/Lbox,2); nGpw++;
  }
}

/* LU with partial pivoting: A (N x N row-major) overwritten; returns sign, logabsdet; inv if nonnull */
static void lu_slogdet_inv(double *A, double *sign, double *logabs, double *inv){
  int piv[N]; double sg=1, la=0;
  for(int k=0;k<N;k++){
    int p=k; double best=fabs(A[k*N+k]);
    for(int i=k+1;i<N;i++){double v=fabs(A[i*N+k]); if(v>best){best=v;p=i;}}
    piv[k]=p;
    if(p!=k){sg=-sg; for(int j=0;j<N;j++){double t=A[k*N+j];A[k*N+j]=A[p*N+j];A[p*N+j]=t;}}
    double d=A[k*N+k]; if(d<0)sg=-sg; la+=log(fabs(d));
    for(int i=k+1;i<N;i++){
      double f=A[i*N+k]/d; A[i*N+k]=f;
      for(int j=k+1;j<N;j++) A[i*N+j]-=f*A[k*N+j];
    }
  }
  *sign=sg; *logabs=la;
  if(inv){
    /* solve A_orig X = I using LU + pivots: apply row swaps to identity in order */
    double B[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)B[i][j]=(i==j);
    for(int k=0;k<N;k++) if(piv[k]!=k) for(int j=0;j<N;j++){double t=B[k][j];B[k][j]=B[piv[k]][j];B[piv[k]][j]=t;}
    /* forward L */
    for(int k=0;k<N;k++) for(int i=k+1;i<N;i++){double f=A[i*N+k]; for(int j=0;j<N;j++)B[i][j]-=f*B[k][j];}
    /* back U */
    for(int k=N-1;k>=0;k--){
      for(int j=0;j<N;j++)B[k][j]/=A[k*N+k];
      for(int i=0;i<k;i++){double f=A[i*N+k]; for(int j=0;j<N;j++)B[i][j]-=f*B[k][j];}
    }
    memcpy(inv,B,sizeof(B));
  }
}

typedef struct{
  double d[N][N][2]; double s[N][N];
  double Bm[N][N][2][2];
  double y[N][2];
  double t3[25][N][N][2]; /* complex re,im */
  double gradw[N][N][2]; double lapw[N]; double wi[N];
  double Ebasis[N][8][2];
} WS_t;

/* polynomial helpers: u coeffs cu[9], eta coeffs ce[8] */
static void make_coeffs(const double *th,double *cu,double *ce){
  cu[0]=th[0]; cu[1]=(3*Lc*Lc*th[0]-1.0/3.0)/(Lc*Lc*Lc);
  for(int l=1;l<8;l++)cu[l+1]=th[l];
  for(int l=0;l<8;l++)ce[l]=th[8+l];
}
static inline void poly_val_der(double s,const double *c,int deg,double *val,double *der,double *der2){
  /* f=(s-Lc)^3 P(s) for s<Lc else 0 */
  if(s>=Lc){*val=*der=*der2=0;return;}
  double P=c[deg],Pp=0,Ppp=0;
  for(int l=deg-1;l>=0;l--){Ppp=Ppp*s+2*Pp; Pp=Pp*s+P; P=P*s+c[l];}
  double h=s-Lc;
  *val=h*h*h*P;
  *der=3*h*h*P+h*h*h*Pp;
  *der2=6*h*P+6*h*h*Pp+h*h*h*Ppp;
}

/* log|psi| and sign; optionally fill workspace pair data for eval */
static double logabs_sign(const double *x,const double *th,double cap,double *sign,WS_t *ws,int full){
  double cu[9],ce[8]; make_coeffs(th,cu,ce);
  double r[N][2]; for(int i=0;i<N;i++){r[i][0]=x[2*i];r[i][1]=x[2*i+1];}
  double y[N][2]; memcpy(y,r,sizeof(y));
  double J=0;
  double Zre[25][N]={0},Zim[25][N]={0},diag[25][N]={0};
  double invw[5]; for(int w=0;w<5;w++)invw[w]=1.0/(WS[w]*RS);
  if(full){memset(ws->Bm,0,sizeof(ws->Bm));memset(ws->Ebasis,0,sizeof(ws->Ebasis));}
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    double dx=r[i][0]-r[j][0], dy=r[i][1]-r[j][1];
    dx-=Lbox*round(dx/Lbox); dy-=Lbox*round(dy/Lbox);
    double s2=dx*dx+dy*dy, s=sqrt(s2);
    if(full){ws->d[i][j][0]=dx;ws->d[i][j][1]=dy;ws->d[j][i][0]=-dx;ws->d[j][i][1]=-dy;ws->s[i][j]=ws->s[j][i]=s;}
    double u,up,upp,eta,etap,etapp;
    poly_val_der(s,cu,8,&u,&up,&upp);
    poly_val_der(s,ce,7,&eta,&etap,&etapp);
    J+=u;
    y[i][0]+=eta*dx; y[i][1]+=eta*dy; y[j][0]-=eta*dx; y[j][1]-=eta*dy;
    if(full){
      if(s<Lc&&s>1e-12){
        double cf=etap/s;
        double B00=eta+cf*dx*dx,B01=cf*dx*dy,B11=eta+cf*dy*dy;
        ws->Bm[i][j][0][0]=B00;ws->Bm[i][j][0][1]=B01;ws->Bm[i][j][1][0]=B01;ws->Bm[i][j][1][1]=B11;
        ws->Bm[j][i][0][0]=B00;ws->Bm[j][i][0][1]=B01;ws->Bm[j][i][1][0]=B01;ws->Bm[j][i][1][1]=B11;
        double h=s-Lc,basis=h*h*h,sp=1;
        for(int l=0;l<8;l++){
          double bl=basis*sp; sp*=s;
          ws->Ebasis[i][l][0]+=bl*dx; ws->Ebasis[i][l][1]+=bl*dy;
          ws->Ebasis[j][l][0]-=bl*dx; ws->Ebasis[j][l][1]-=bl*dy;
        }
      }
    }
    if(s<Lc){
      double cut=pow(1-s2/(Lc*Lc),3);
      /* zeta powers */
      double zpre[7],zpim[7]; zpre[0]=1;zpim[0]=0;
      for(int m=1;m<=6;m++){zpre[m]=zpre[m-1]*dx-zpim[m-1]*dy;zpim[m]=zpre[m-1]*dy+zpim[m-1]*dx;}
      for(int w=0;w<5;w++){
        double gw=exp(-s2*invw[w]*invw[w]/2)*cut;
        double iwp=1;
        for(int mi=0;mi<5;mi++){
          int m=MS[mi];
          /* iwp = invw^m : advance from previous m */
          static const int dm[5]={1,1,1,1,2};
          for(int q=0;q<dm[mi];q++)iwp*=invw[w];
          double tre=gw*zpre[m]*iwp, tim=gw*zpim[m]*iwp;
          int a=w*5+mi;
          Zre[a][i]+=tre; Zim[a][i]+=tim;
          double sgn=(m%2)?-1:1;
          Zre[a][j]+=sgn*tre; Zim[a][j]+=sgn*tim;
          double ab=tre*tre+tim*tim; diag[a][i]+=ab; diag[a][j]+=ab;
          if(full){
            ws->t3[a][i][j][0]=tre;ws->t3[a][i][j][1]=tim;
            ws->t3[a][j][i][0]=sgn*tre;ws->t3[a][j][i][1]=sgn*tim;
          }
        }
      }
    } else if(full){
      for(int a=0;a<25;a++){ws->t3[a][i][j][0]=ws->t3[a][i][j][1]=ws->t3[a][j][i][0]=ws->t3[a][j][i][1]=0;}
    }
  }
  /* plane-wave Jastrow via structure factors */
  for(int g=0;g<nGpw;g++){
    double sre=0,sim=0;
    for(int i=0;i<N;i++){double ph=Gpw[g][0]*r[i][0]+Gpw[g][1]*r[i][1];sre+=cos(ph);sim+=sin(ph);}
    J+=th[16+Gpw_shell[g]]*((sre*sre+sim*sim)-N)/2;
  }
  double wi[N]={0};
  for(int a=0;a<25;a++)for(int i=0;i<N;i++){
    double f=-(Zre[a][i]*Zre[a][i]+Zim[a][i]*Zim[a][i]-diag[a][i])/N;
    wi[i]+=th[24+a]*f;
  }
  for(int i=0;i<N;i++)J+=cap*tanh(wi[i]/cap);
  if(full){memcpy(ws->y,y,sizeof(y));memcpy(ws->wi,wi,sizeof(wi));}
  /* determinant */
  double A[N][N];
  for(int i=0;i<N;i++){
    A[i][0]=1;
    for(int k=0;k<28;k++){
      double ph=khalf[k][0]*y[i][0]+khalf[k][1]*y[i][1];
      A[i][1+k]=cos(ph); A[i][29+k]=sin(ph);
    }
  }
  double sg,la; lu_slogdet_inv(&A[0][0],&sg,&la,NULL);
  *sign=sg;
  return J+la;
}

static double ewald_V(const double *x){
  double alpha=5.0/Lbox, A=Lbox*Lbox;
  double r[N][2]; for(int i=0;i<N;i++){r[i][0]=x[2*i];r[i][1]=x[2*i+1];}
  double real=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    double dx=r[i][0]-r[j][0],dy=r[i][1]-r[j][1];
    dx-=Lbox*round(dx/Lbox);dy-=Lbox*round(dy/Lbox);
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
      double ex=dx+a*Lbox,ey=dy+b*Lbox,d2=ex*ex+ey*ey;
      if(d2<320.0*320.0){double d=sqrt(d2);real+=erfc(alpha*d)/d;}
    }
  }
  /* i=j images */
  double selfimg=0;
  for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++){
    if(!a&&!b)continue; double d=Lbox*sqrt(a*a+b*b); selfimg+=erfc(alpha*d)/d;
  }
  real+=0.5*N*selfimg;
  /* reciprocal, separable */
  int M=7;
  double exre[N][15],exim[N][15],eyre[N][15],eyim[N][15];
  for(int i=0;i<N;i++)for(int m=-M;m<=M;m++){
    double phx=2*M_PI*m*r[i][0]/Lbox, phy=2*M_PI*m*r[i][1]/Lbox;
    exre[i][m+M]=cos(phx);exim[i][m+M]=sin(phx);eyre[i][m+M]=cos(phy);eyim[i][m+M]=sin(phy);
  }
  double rec=0;
  for(int a=-M;a<=M;a++)for(int b=-M;b<=M;b++){
    if(!a&&!b)continue;
    double sre=0,sim=0;
    for(int i=0;i<N;i++){
      sre+=exre[i][a+M]*eyre[i][b+M]-exim[i][a+M]*eyim[i][b+M];
      sim+=exre[i][a+M]*eyim[i][b+M]+exim[i][a+M]*eyre[i][b+M];
    }
    double g=2*M_PI/Lbox*sqrt(a*a+b*b);
    rec+=(2*M_PI/g)*erfc(g/(2*alpha))*(sre*sre+sim*sim);
  }
  rec*=0.5/A;
  return real+rec-N*alpha/sqrt(M_PI)-sqrt(M_PI)*N*N/(A*alpha);
}

/* full eval: eloc, logabs, sign, O[35] */
static void eval_all(const double *x,const double *th,double cap,double *out,WS_t *ws){
  double cu[9],ce[8]; make_coeffs(th,cu,ce);
  double sign; double logabs=logabs_sign(x,th,cap,&sign,ws,1);
  double r[N][2]; for(int i=0;i<N;i++){r[i][0]=x[2*i];r[i][1]=x[2*i+1];}
  double grad[N][2]={0}; double lap=0;
  double O[49]={0};
  /* pair Jastrow grad/lap and O_u */
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    double dx=ws->d[i][j][0],dy=ws->d[i][j][1],s=ws->s[i][j];
    if(s>=Lc||s<1e-12)continue;
    double u,up,upp; poly_val_der(s,cu,8,&u,&up,&upp);
    double fx=up*dx/s, fy=up*dy/s;
    grad[i][0]+=fx;grad[i][1]+=fy;grad[j][0]-=fx;grad[j][1]-=fy;
    lap+=2*(upp+up/s);
    double h=s-Lc,basis=h*h*h;
    O[0]+=basis*(1+3*s/Lc);
    double sp=s*s;
    for(int l=1;l<8;l++){O[l]+=basis*sp;sp*=s;} /* free[l] multiplies s^{l+1} */
  }
  /* plane-wave grad/lap/O_p */
  for(int g=0;g<nGpw;g++){
    double sre=0,sim=0; double cph[N],sph[N];
    for(int i=0;i<N;i++){double ph=Gpw[g][0]*r[i][0]+Gpw[g][1]*r[i][1];cph[i]=cos(ph);sph[i]=sin(ph);sre+=cph[i];sim+=sph[i];}
    double S2=sre*sre+sim*sim;
    int sh=Gpw_shell[g];
    O[16+sh]+=(S2-N)/2;
    lap+=th[16+sh]*Gpw_g2[g]*(N-S2);
    for(int i=0;i<N;i++){
      /* -Im[conj(S) e^{i ph}] = -(sre*sph - sim*cph) */
      double coef=-th[16+sh]*(sre*sph[i]-sim*cph[i]);
      grad[i][0]+=coef*Gpw[g][0]; grad[i][1]+=coef*Gpw[g][1];
    }
  }
  /* determinant quantities */
  double A[N][N],Ainv[N][N];
  double cph[N][28],sph[N][28];
  for(int i=0;i<N;i++){
    A[i][0]=1;
    for(int k=0;k<28;k++){
      double ph=khalf[k][0]*ws->y[i][0]+khalf[k][1]*ws->y[i][1];
      cph[i][k]=cos(ph);sph[i][k]=sin(ph);
      A[i][1+k]=cph[i][k];A[i][29+k]=sph[i][k];
    }
  }
  double sg,la; lu_slogdet_inv(&A[0][0],&sg,&la,&Ainv[0][0]);
  /* M[alpha][i] = Ainv[alpha][i] (inverse of A as matrix with rows i, cols alpha) */
  double P[2][N][N]={0}; /* P[a][i][alpha] */
  for(int i=0;i<N;i++)for(int k=0;k<28;k++){
    P[0][i][1+k]=-khalf[k][0]*sph[i][k]; P[1][i][1+k]=-khalf[k][1]*sph[i][k];
    P[0][i][29+k]=khalf[k][0]*cph[i][k]; P[1][i][29+k]=khalf[k][1]*cph[i][k];
  }
  double v[N][2]={0};
  for(int i=0;i<N;i++)for(int al=0;al<N;al++){
    double m=Ainv[al][i];
    v[i][0]+=m*P[0][i][al]; v[i][1]+=m*P[1][i][al];
  }
  /* O_eta */
  for(int l=0;l<8;l++){double ssum=0;for(int i=0;i<N;i++)ssum+=v[i][0]*ws->Ebasis[i][l][0]+v[i][1]*ws->Ebasis[i][l][1];O[8+l]=ssum;}
  /* backflow Jacobian pieces: D_i, grad logdet, lap logdet */
  double D[N][2][2]={0};
  for(int i=0;i<N;i++){D[i][0][0]=1;D[i][1][1]=1;
    for(int j=0;j<N;j++)for(int a=0;a<2;a++)for(int b=0;b<2;b++)D[i][a][b]+=ws->Bm[i][j][a][b];}
  for(int k=0;k<N;k++){
    double gx=D[k][0][0]*v[k][0]+D[k][1][0]*v[k][1];
    double gy=D[k][0][1]*v[k][0]+D[k][1][1]*v[k][1];
    for(int i=0;i<N;i++){
      gx-=ws->Bm[i][k][0][0]*v[i][0]+ws->Bm[i][k][1][0]*v[i][1];
      gy-=ws->Bm[i][k][0][1]*v[i][0]+ws->Bm[i][k][1][1]*v[i][1];
    }
    grad[k][0]+=gx;grad[k][1]+=gy;
  }
  /* second-derivative term v . 2 sum_j (eta''+3eta'/s) d_ij */
  {
    double vec[N][2]={0};
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      double s=ws->s[i][j]; if(s>=Lc||s<1e-12)continue;
      double eta,etap,etapp; poly_val_der(s,ce,7,&eta,&etap,&etapp);
      double cf=etapp+3*etap/s;
      vec[i][0]+=cf*ws->d[i][j][0];vec[i][1]+=cf*ws->d[i][j][1];
      vec[j][0]-=cf*ws->d[i][j][0];vec[j][1]-=cf*ws->d[i][j][1];
    }
    for(int i=0;i<N;i++)lap+=2*(v[i][0]*vec[i][0]+v[i][1]*vec[i][1]);
  }
  /* Hessian contraction */
  {
    /* Z_a[i][j] = sum_beta P[a][i][beta] M[beta][j] */
    static _Thread_local double Z[2][N][N];
    for(int a=0;a<2;a++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
      double ssum=0; for(int be=0;be<N;be++)ssum+=P[a][i][be]*Ainv[be][j]; Z[a][i][j]=ssum;
    }
    /* G[i][j][a][ap] = sum_k (B_ik B_jk)[a][ap] */
    static _Thread_local double Gm[N][N][2][2];
    memset(Gm,0,sizeof(Gm));
    for(int k=0;k<N;k++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
      double b00=ws->Bm[i][k][0][0],b01=ws->Bm[i][k][0][1],b10=ws->Bm[i][k][1][0],b11=ws->Bm[i][k][1][1];
      double c00=ws->Bm[j][k][0][0],c01=ws->Bm[j][k][0][1],c10=ws->Bm[j][k][1][0],c11=ws->Bm[j][k][1][1];
      Gm[i][j][0][0]+=b00*c00+b01*c10; Gm[i][j][0][1]+=b00*c01+b01*c11;
      Gm[i][j][1][0]+=b10*c00+b11*c10; Gm[i][j][1][1]+=b10*c01+b11*c11;
    }
    double S11=0,S12=0,S22=0;
    for(int k=0;k<N;k++){
      double dv0=D[k][0][0]*v[k][0]+D[k][0][1]*v[k][1];
      double dv1=D[k][1][0]*v[k][0]+D[k][1][1]*v[k][1];
      S11+=dv0*dv0+dv1*dv1;
    }
    for(int j=0;j<N;j++)for(int k=0;k<N;k++){
      /* (B_jk D_k)[a][ap] */
      double BD[2][2];
      for(int a=0;a<2;a++)for(int ap=0;ap<2;ap++)
        BD[a][ap]=ws->Bm[j][k][a][0]*D[k][0][ap]+ws->Bm[j][k][a][1]*D[k][1][ap];
      for(int a=0;a<2;a++)for(int ap=0;ap<2;ap++)
        S12+=Z[a][j][k]*Z[ap][k][j]*BD[a][ap];
    }
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)
      for(int a=0;a<2;a++)for(int ap=0;ap<2;ap++)
        S22+=Z[a][i][j]*Z[ap][j][i]*Gm[i][j][a][ap];
    double HcK=S11-2*S12+S22;
    /* diag part */
    double diagpart=0;
    for(int i=0;i<N;i++){
      double Hd[2][2]={0};
      for(int k=0;k<28;k++){
        double coef=-(Ainv[1+k][i]*cph[i][k]+Ainv[29+k][i]*sph[i][k]);
        Hd[0][0]+=coef*khalf[k][0]*khalf[k][0];
        Hd[0][1]+=coef*khalf[k][0]*khalf[k][1];
        Hd[1][0]+=coef*khalf[k][1]*khalf[k][0];
        Hd[1][1]+=coef*khalf[k][1]*khalf[k][1];
      }
      double S[2][2]={0};
      for(int a=0;a<2;a++)for(int ap=0;ap<2;ap++){
        S[a][ap]+=D[i][a][0]*D[i][ap][0]+D[i][a][1]*D[i][ap][1];
        for(int k=0;k<N;k++)S[a][ap]+=ws->Bm[i][k][a][0]*ws->Bm[i][k][ap][0]+ws->Bm[i][k][a][1]*ws->Bm[i][k][ap][1];
      }
      for(int a=0;a<2;a++)for(int ap=0;ap<2;ap++)diagpart+=Hd[a][ap]*S[a][ap];
    }
    lap+=diagpart-HcK;
  }
  /* three-body derivatives */
  memset(ws->gradw,0,sizeof(ws->gradw)); memset(ws->lapw,0,sizeof(ws->lapw));
  double hp[N],hpp[N];
  for(int i=0;i<N;i++){
    double t=tanh(ws->wi[i]/cap);
    hp[i]=1-t*t; hpp[i]=-(2.0/cap)*(1-t*t)*t;
  }
  for(int w=0;w<5;w++){
    double wv=WS[w]*RS;
    for(int mi=0;mi<5;mi++){
      int m=MS[mi],a=w*5+mi;
      double Zre[N]={0},Zim[N]={0};
      for(int i=0;i<N;i++)for(int j=0;j<N;j++){Zre[i]+=ws->t3[a][i][j][0];Zim[i]+=ws->t3[a][i][j][1];}
      for(int i=0;i<N;i++){
        double diag=0; for(int j=0;j<N;j++)diag+=ws->t3[a][i][j][0]*ws->t3[a][i][j][0]+ws->t3[a][i][j][1]*ws->t3[a][i][j][1];
        double f=-(Zre[i]*Zre[i]+Zim[i]*Zim[i]-diag)/N;
        O[24+a]+=hp[i]*f;
        /* A_i=sum_j D_ij, B_i=sum_j conj(t_ij)D_ij, sums for lap */
        double Are[2]={0,0},Aim[2]={0,0},Bre[2]={0,0},Bim[2]={0,0};
        double sumD2=0,Lre=0,Lim=0,ctL=0;
        for(int j=0;j<N;j++){
          if(j==i)continue;
          double dx=ws->d[i][j][0],dy=ws->d[i][j][1],s=ws->s[i][j];
          if(s>=Lc)continue;
          double tre=ws->t3[a][i][j][0],tim=ws->t3[a][i][j][1];
          double s2=s*s;
          double q=-1.0/(2*wv*wv)-3.0/(Lc*Lc-s2);
          double qp=-3.0/((Lc*Lc-s2)*(Lc*Lc-s2));
          /* D = t*[2q d + m*(1,i)/zeta]; 1/zeta=(dx-i dy)/s2 */
          double ax=2*q*dx+m*dx/s2, ay=m*(-dy)/s2;      /* complex factor for D_x: ax + i ay */
          double bx=2*q*dy+m*dy/s2, by=m*dx/s2;        /* D_y factor: bx + i by  (i/zeta = (dy + i dx)/s2) */
          double Dre[2],Dim[2];
          Dre[0]=tre*ax-tim*ay; Dim[0]=tre*ay+tim*ax;
          Dre[1]=tre*bx-tim*by; Dim[1]=tre*by+tim*bx;
          for(int c=0;c<2;c++){
            Are[c]+=Dre[c];Aim[c]+=Dim[c];
            Bre[c]+=tre*Dre[c]+tim*Dim[c];       /* Re conj(t)D */
            Bim[c]+=tre*Dim[c]-tim*Dre[c];       /* Im conj(t)D */
            sumD2+=Dre[c]*Dre[c]+Dim[c]*Dim[c];
          }
          double lfac=4*s2*(qp+q*q)+4*(m+1)*q;
          double Lre_ij=tre*lfac, Lim_ij=tim*lfac;
          Lre+=Lre_ij;Lim+=Lim_ij;
          ctL+=tre*Lre_ij+tim*Lim_ij;
          /* grad_j f_i */
          double cre=Zre[i]-tre, cim=-(Zim[i]-tim); /* conj(Z_i - t_ij) */
          for(int c=0;c<2;c++){
            double re=cre*Dre[c]-cim*Dim[c];
            ws->gradw[i][j][c]+=th[24+a]*(2.0/N)*re;
          }
        }
        for(int c=0;c<2;c++){
          double re=(Zre[i]*Are[c]+Zim[i]*Aim[c])-Bre[c]; /* Re[conj(Z)A - B] */
          ws->gradw[i][i][c]+=th[24+a]*(-(2.0/N))*re;
        }
        double A2=Are[0]*Are[0]+Aim[0]*Aim[0]+Are[1]*Are[1]+Aim[1]*Aim[1];
        double czL=Zre[i]*Lre+Zim[i]*Lim;
        ws->lapw[i]+=th[24+a]*(-(1.0/N))*(2*A2-2*sumD2+4*(czL-ctL));
      }
    }
  }
  for(int k=0;k<N;k++)for(int i=0;i<N;i++){
    grad[k][0]+=hp[i]*ws->gradw[i][k][0];
    grad[k][1]+=hp[i]*ws->gradw[i][k][1];
  }
  for(int i=0;i<N;i++){
    double gw2=0;
    for(int k=0;k<N;k++)gw2+=ws->gradw[i][k][0]*ws->gradw[i][k][0]+ws->gradw[i][k][1]*ws->gradw[i][k][1];
    lap+=hpp[i]*gw2+hp[i]*ws->lapw[i];
  }
  double g2=0; for(int i=0;i<N;i++)g2+=grad[i][0]*grad[i][0]+grad[i][1]*grad[i][1];
  double eloc=-0.5*(lap+g2)+ewald_V(x);
  out[0]=eloc;out[1]=logabs;out[2]=sign;
  for(int k=0;k<49;k++)out[3+k]=O[k];
}

/* RNG */
typedef struct{uint64_t s; double spare; int has;} RNG;
static uint64_t rng_next(RNG*r){uint64_t z=(r->s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static double rng_u(RNG*r){return (rng_next(r)>>11)*(1.0/9007199254740992.0);}
static double rng_g(RNG*r){
  if(r->has){r->has=0;return r->spare;}
  double u1,u2; do{u1=rng_u(r);}while(u1<1e-300); u2=rng_u(r);
  double rad=sqrt(-2*log(u1)),th=2*M_PI*u2;
  r->spare=rad*sin(th);r->has=1;return rad*cos(th);
}

static void read_params(const char*path,double*th,double*cap){
  FILE*f=fopen(path,"r"); if(!f){perror(path);exit(1);}
  for(int i=0;i<49;i++)if(fscanf(f,"%lf",&th[i])!=1){fprintf(stderr,"params short\n");exit(1);}
  if(fscanf(f,"%lf",cap)!=1){fprintf(stderr,"cap missing\n");exit(1);}
  fclose(f);
}

int main(int argc,char**argv){
  init_consts();
  if(argc<2){fprintf(stderr,"mode required\n");return 1;}
  if(!strcmp(argv[1],"sample")){
    /* sample params seed chains warmup perchain thin step initmode outfile [initfile] */
    double th[49],cap; read_params(argv[2],th,&cap);
    uint64_t seed=strtoull(argv[3],NULL,10);
    int chains=atoi(argv[4]),warm=atoi(argv[5]),per=atoi(argv[6]),thin=atoi(argv[7]);
    double step0=atof(argv[8]); const char*initmode=argv[9]; const char*outpath=argv[10];
    double *initX=NULL;
    if(!strcmp(initmode,"file")){
      FILE*f=fopen(argv[11],"rb"); if(!f){perror(argv[11]);return 1;}
      int64_t hdr[3]; if(fread(hdr,8,3,f)!=3)return 1;
      initX=malloc(sizeof(double)*hdr[0]*hdr[1]*114);
      if(fread(initX,8,hdr[0]*hdr[1]*114,f)!=(size_t)(hdr[0]*hdr[1]*114))return 1;
      fclose(f);
      /* use last config of each chain (chain-major); if fewer chains, wrap */
      /* store stride info in globals via static hack: encode in initX pointer arithmetic below */
      /* hdr saved in file-scope variables */
      extern int64_t init_chains,init_per; init_chains=hdr[0];init_per=hdr[1];
    }
    double *X=malloc(sizeof(double)*chains*per*114);
    double *LA=malloc(sizeof(double)*chains*per);
    double *acc=malloc(sizeof(double)*chains);
    #pragma omp parallel
    {
      WS_t *ws=malloc(sizeof(WS_t));
      #pragma omp for schedule(dynamic)
      for(int ch=0;ch<chains;ch++){
        RNG rng={seed+0x1234567ULL*ch+1,0,0};
        double x[114];
        if(!strcmp(initmode,"uniform")){
          for(int i=0;i<114;i++)x[i]=rng_u(&rng)*Lbox;
        }else if(!strcmp(initmode,"cluster")){
          /* 20 electrons tight cluster at center, rest uniform */
          for(int i=0;i<N;i++){
            if(i<15){x[2*i]=Lbox/2+2.0*rng_g(&rng);x[2*i+1]=Lbox/2+2.0*rng_g(&rng);}
            else{x[2*i]=rng_u(&rng)*Lbox;x[2*i+1]=rng_u(&rng)*Lbox;}
          }
        }else if(!strcmp(initmode,"cluster2")){
          for(int i=0;i<N;i++){
            if(i<15){x[2*i]=Lbox/2+2.0*rng_g(&rng);x[2*i+1]=Lbox/2+2.0*rng_g(&rng);}
            else{double ang=2*M_PI*rng_u(&rng),rad=36+3*rng_g(&rng);
              x[2*i]=Lbox/2+rad*cos(ang);x[2*i+1]=Lbox/2+rad*sin(ang);}
          }
        }else if(!strcmp(initmode,"squeeze")){
          for(int i=0;i<114;i++)x[i]=Lbox/2+0.5*(rng_u(&rng)*Lbox-Lbox/2);
        }else if(!strcmp(initmode,"file")){
          extern int64_t init_chains,init_per;
          int src=ch%init_chains;
          memcpy(x,&initX[((int64_t)src*init_per+(init_per-1))*114],sizeof(x));
        }else{fprintf(stderr,"initmode?\n");exit(1);}
        double sign; double la=logabs_sign(x,th,cap,&sign,ws,0);
        double step=step0; long nacc=0,ntot=0;
        int total=warm+per*thin;
        for(int st=0;st<total;st++){
          double xn[114]; memcpy(xn,x,sizeof(x));
          for(int q=0;q<4;q++){int i=(int)(rng_u(&rng)*N); if(i>=N)i=N-1;
            xn[2*i]+=step*rng_g(&rng); xn[2*i+1]+=step*rng_g(&rng);
            xn[2*i]-=Lbox*floor(xn[2*i]/Lbox); xn[2*i+1]-=Lbox*floor(xn[2*i+1]/Lbox);}
          double sgn2; double la2=logabs_sign(xn,th,cap,&sgn2,ws,0);
          ntot++;
          if(log(rng_u(&rng))<2*(la2-la)){memcpy(x,xn,sizeof(x));la=la2;nacc++;}
          if(st<warm&&(st+1)%50==0){
            double rate=(double)nacc/ntot;
            step*=exp(0.7*(rate-0.45)); if(step<0.05)step=0.05; if(step>60)step=60;
            nacc=0;ntot=0;
          }
          if(st>=warm&&(st-warm+1)%thin==0){
            int idx=(st-warm+1)/thin-1;
            memcpy(&X[((int64_t)ch*per+idx)*114],x,sizeof(x));
            LA[ch*per+idx]=la;
          }
        }
        acc[ch]=(double)nacc/(ntot?ntot:1);
        fprintf(stderr,"chain %d done step %.3f acc %.3f la %.2f\n",ch,step,acc[ch],la);
      }
      free(ws);
    }
    FILE*f=fopen(outpath,"wb");
    int64_t hdr[3]={chains,per,114}; fwrite(hdr,8,3,f);
    fwrite(X,8,(size_t)chains*per*114,f);
    fwrite(LA,8,(size_t)chains*per,f);
    fwrite(acc,8,chains,f);
    fclose(f);
    return 0;
  }
  if(!strcmp(argv[1],"eval")||!strcmp(argv[1],"ewald")){
    int doeval=!strcmp(argv[1],"eval");
    double th[49],cap; const char*inpath,*outpath;
    if(doeval){read_params(argv[2],th,&cap);inpath=argv[3];outpath=argv[4];}
    else{inpath=argv[2];outpath=argv[3];}
    FILE*f=fopen(inpath,"rb"); if(!f){perror(inpath);return 1;}
    int64_t hdr[3]; if(fread(hdr,8,3,f)!=3)return 1;
    int64_t ns=hdr[0]*hdr[1];
    double *X=malloc(sizeof(double)*ns*114);
    if(fread(X,8,ns*114,f)!=(size_t)(ns*114))return 1;
    fclose(f);
    int ncol=doeval?52:1;
    double *out=malloc(sizeof(double)*ns*ncol);
    #pragma omp parallel
    {
      WS_t *ws=malloc(sizeof(WS_t));
      #pragma omp for schedule(dynamic)
      for(int64_t i=0;i<ns;i++){
        if(doeval)eval_all(&X[i*114],th,cap,&out[i*ncol],ws);
        else out[i]=ewald_V(&X[i*114]);
      }
      free(ws);
    }
    f=fopen(outpath,"wb");
    int64_t oh[2]={ns,ncol}; fwrite(oh,8,2,f); fwrite(out,8,ns*ncol,f); fclose(f);
    return 0;
  }
  fprintf(stderr,"unknown mode\n");return 1;
}
int64_t init_chains=0,init_per=0;
