// Stand-alone sampler for the stripe Slater-Jastrow-doublon-holon state of PR #138.
// Same proposals as the verifier's samplers (qrec_verify/score.py at 514417e, NetKet 3.22.4 ExchangeRule):
//   hop: uniform over bonds (same spin) whose two ends differ, with the log(n/n') correction
//   site exchange: swap both spins of two distinct uniform sites
// One sweep = n_sites proposals. Determinant ratios by rank-1 updates of the inverse, refreshed from
// scratch every REFRESH sweeps (the largest disagreement seen is reported).
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#define N 384
#define NF 176
#define LX 8
#define LY 48
#define MAXN 12
typedef double real;
static real *Mx[2]; static real *Vc, *Vs; static real gg, g1, g2, U = 8.0;
static int nn[N][4], nnn[N][4];
static int (*cl)[2]; static int ncl; static int cdeg; static int cadj[N][MAXN];  // sampler clusters
static inline int S(int x, int y){ return ((x+LX)%LX)*LY + (y+LY)%LY; }
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(rng_t*r){uint64_t*s=r->s,a=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return a;}
static inline double uni(rng_t*r){return (nxt(r)>>11)*0x1.0p-53;}
static inline int below(rng_t*r,int n){return (int)(((__uint128_t)nxt(r)*(uint64_t)n)>>64);}
static void seed(rng_t*r,uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;r->s[i]=z^(z>>31);}}
typedef struct {
  int8_t occ[2][N]; int pos[2][N]; int at[2][NF];   // pos: electron index at site, at: site of electron
  real B[2][NF][NF] __attribute__((aligned(64)));   // B[k][m] = Ainv[m][k]
  real ld[2]; int sg[2]; real Wc[N], Ws[N], J; int nact; rng_t r; long acc, prop;
} chain;
static inline real dot(const real*restrict a,const real*restrict b,int n){real s=0;
#pragma omp simd reduction(+:s)
  for(int i=0;i<n;i++)s+=a[i]*b[i];return s;}
static inline void axpy(real a,const real*restrict x,real*restrict y,int n){
#pragma omp simd
  for(int i=0;i<n;i++)y[i]+=a*x[i];}
static int lu_inv(real*A,real*inv,real*ld,int*sg){ // A[NF][NF] row major, destroyed; inv = A^-1 transposed
  int n=NF;int p[NF];*ld=0;*sg=1; static __thread real I[NF][NF];
  memset(I,0,sizeof I);for(int i=0;i<n;i++)p[i]=i;
  for(int i=0;i<n;i++)I[i][i]=1;
  for(int c=0;c<n;c++){int b=c;real m=fabs(A[c*n+c]);for(int i=c+1;i<n;i++)if(fabs(A[i*n+c])>m){m=fabs(A[i*n+c]);b=i;}
    if(m<1e-300)return 0;
    if(b!=c){*sg=-*sg;for(int j=0;j<n;j++){real t=A[c*n+j];A[c*n+j]=A[b*n+j];A[b*n+j]=t;t=I[c][j];I[c][j]=I[b][j];I[b][j]=t;}}
    real d=A[c*n+c];*ld+=log(fabs(d));if(d<0)*sg=-*sg;
    real id=1/d;for(int j=c;j<n;j++)A[c*n+j]*=id;for(int j=0;j<n;j++)I[c][j]*=id;
    for(int i=0;i<n;i++)if(i!=c){real f=A[i*n+c];if(f!=0){axpy(-f,A+c*n+c,A+i*n+c,n-c);axpy(-f,I[c],I[i],n);}}}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)inv[j*n+i]=I[i][j];
  return 1;}
static inline int D(chain*c,int i){return c->occ[0][i]&c->occ[1][i];}
static inline int H(chain*c,int i){return !(c->occ[0][i]|c->occ[1][i]);}
static real jfull(chain*c,real*Wc,real*Ws){real nt[N],st[N];real j=0;for(int i=0;i<N;i++){nt[i]=c->occ[0][i]+c->occ[1][i];st[i]=c->occ[1][i]-c->occ[0][i];j+=gg*D(c,i);}
  for(int i=0;i<N;i++){Wc[i]=dot(Vc+i*N,nt,N);Ws[i]=dot(Vs+i*N,st,N);j+=0.5*(nt[i]*Wc[i]+st[i]*Ws[i]);}
  int a=0,b=0;for(int i=0;i<N;i++)for(int k=0;k<4;k++){a+=D(c,i)*H(c,nn[i][k]);b+=D(c,i)*H(c,nnn[i][k]);}
  return j+g1*a+g2*b;}
static int refresh(chain*c,real*drift){static __thread real A[NF*NF];
  for(int s=0;s<2;s++){int k=0;int8_t*o=c->occ[s];
    // keep canonical (site) order so the sign is the verifier's
    for(int i=0;i<N;i++){c->pos[s][i]=-1;if(o[i]){c->at[s][k]=i;c->pos[s][i]=k;memcpy(A+k*NF,Mx[s]+i*NF,NF*sizeof(real));k++;}}
    if(k!=NF){fprintf(stderr,"bad count\n");exit(1);}
    real old=c->ld[s];if(!lu_inv(A,&c->B[s][0][0],&c->ld[s],&c->sg[s]))return 0;
    if(drift&&fabs(old-c->ld[s])>*drift)*drift=fabs(old-c->ld[s]);}
  real oj=c->J;c->J=jfull(c,c->Wc,c->Ws);if(drift&&fabs(oj-c->J)>*drift)*drift=fabs(oj-c->J);
  c->nact=0;for(int s=0;s<2;s++)for(int e=0;e<ncl;e++)c->nact+=c->occ[s][cl[e][0]]!=c->occ[s][cl[e][1]];
  return 1;}
static inline void dhsum(chain*c,int a,int b,int*x,int*y){ // doublon-holon pairs on bonds touching a or b, once
  int p=0,q=0;int da=D(c,a),ha=H(c,a),db=D(c,b),hb=H(c,b);
  for(int k=0;k<4;k++){int i=nn[a][k];p+=da*H(c,i)+ha*D(c,i);i=nn[b][k];if(i!=a)p+=db*H(c,i)+hb*D(c,i);
    i=nnn[a][k];q+=da*H(c,i)+ha*D(c,i);i=nnn[b][k];if(i!=a)q+=db*H(c,i)+hb*D(c,i);}
  *x=p;*y=q;}
// Jastrow change when the occupations of a and b in the spins of mask are swapped (state left unchanged)
static real djas(chain*c,int a,int b,int mask){
  int na=c->occ[0][a]+c->occ[1][a],sa=c->occ[1][a]-c->occ[0][a],d0=D(c,a)+D(c,b),p,q,p2,q2;dhsum(c,a,b,&p,&q);
  for(int s=0;s<2;s++)if(mask>>s&1){int8_t t=c->occ[s][a];c->occ[s][a]=c->occ[s][b];c->occ[s][b]=t;}
  int dn=c->occ[0][a]+c->occ[1][a]-na,ds=c->occ[1][a]-c->occ[0][a]-sa,d1=D(c,a)+D(c,b);dhsum(c,a,b,&p2,&q2);
  for(int s=0;s<2;s++)if(mask>>s&1){int8_t t=c->occ[s][a];c->occ[s][a]=c->occ[s][b];c->occ[s][b]=t;}
  return gg*(d1-d0)+dn*(c->Wc[a]-c->Wc[b])+0.5*dn*dn*(Vc[a*N+a]+Vc[b*N+b]-2*Vc[a*N+b])
    +ds*(c->Ws[a]-c->Ws[b])+0.5*ds*ds*(Vs[a*N+a]+Vs[b*N+b]-2*Vs[a*N+b])+g1*(p2-p)+g2*(q2-q);}
static int actaround(chain*c,int s,int a,int b){int n=0;int8_t*o=c->occ[s];for(int k=0;k<cdeg;k++){n+=o[a]!=o[cadj[a][k]];int i=cadj[b][k];if(i!=a)n+=o[b]!=o[i];}return n;}
static void apply(chain*c,int s,int i,int j,real r){ // electron i -> j, ratio r
  int k=c->pos[s][i];real*v=Mx[s]+j*NF;real(*B)[NF]=c->B[s];real tk[NF];real ir=1/r;
  for(int m=0;m<NF;m++)tk[m]=B[k][m]*ir;
  for(int l=0;l<NF;l++)if(l!=k)axpy(-dot(v,B[l],NF),tk,B[l],NF);
  memcpy(B[k],tk,sizeof tk);
  c->ld[s]+=log(fabs(r));c->occ[s][i]=0;c->occ[s][j]=1;c->pos[s][i]=-1;c->pos[s][j]=k;c->at[s][k]=j;
  int q=1,z=s?1:-1;axpy(-q,Vc+i*N,c->Wc,N);axpy(q,Vc+j*N,c->Wc,N);axpy(-z,Vs+i*N,c->Ws,N);axpy(z,Vs+j*N,c->Ws,N);}
static void sweep(chain*c,double pex){for(int t=0;t<N;t++){c->prop++;
  if(uni(&c->r)<pex){int a=below(&c->r,N),b=(a+1+below(&c->r,N-1))%N;int mask=0;real r[2]={1,1};int f[2],g[2];
      for(int s=0;s<2;s++)if(c->occ[s][a]!=c->occ[s][b]){mask|=1<<s;f[s]=c->occ[s][a]?a:b;g[s]=a+b-f[s];r[s]=dot(Mx[s]+g[s]*NF,c->B[s][c->pos[s][f[s]]],NF);}
      if(!mask){c->acc++;continue;}
      real dj=djas(c,a,b,mask),p=r[0]*r[1]*exp(dj);
      if(uni(&c->r)<p*p){c->acc++;for(int s=0;s<2;s++)if(mask>>s&1){int o=actaround(c,s,a,b);apply(c,s,f[s],g[s],r[s]);c->nact+=actaround(c,s,a,b)-o;}c->J+=dj;}
  }else{int s,a,b;do{int e=below(&c->r,2*ncl);s=e>=ncl;if(s)e-=ncl;a=cl[e][0];b=cl[e][1];}while(c->occ[s][a]==c->occ[s][b]);
      int i=c->occ[s][a]?a:b,j=a+b-i;real r=dot(Mx[s]+j*NF,c->B[s][c->pos[s][i]],NF);
      int o=actaround(c,s,a,b);c->occ[s][i]=0;c->occ[s][j]=1;int w=actaround(c,s,a,b);c->occ[s][i]=1;c->occ[s][j]=0;
      int n2=c->nact+w-o;real dj=djas(c,a,b,1<<s),p=r*exp(dj);
      if(uni(&c->r)<p*p*c->nact/n2){c->acc++;apply(c,s,i,j,r);c->nact=n2;c->J+=dj;}}}}
static real eloc(chain*c){real e=0;for(int i=0;i<N;i++)e+=U*D(c,i);
  for(int s=0;s<2;s++)for(int k=0;k<NF;k++){int i=c->at[s][k];for(int d=0;d<4;d++){int j=nn[i][d];if(!c->occ[s][j])e-=dot(Mx[s]+j*NF,c->B[s][k],NF)*exp(djas(c,i,j,1<<s));}}
  return e;}
static void*rd(const char*dir,const char*f,size_t n){char p[512];snprintf(p,512,"%s/%s",dir,f);FILE*h=fopen(p,"rb");void*b=aligned_alloc(64,(n+63)/64*64);if(!h||fread(b,1,n,h)!=n){fprintf(stderr,"read %s\n",p);exit(1);}fclose(h);return b;}
int main(int ac,char**av){ // dir out chains burn steps thin pex dmax seed start(rand|file) [mode]
  const char*dir=av[1],*out=av[2];int nc=atoi(av[3]),burn=atoi(av[4]),steps=atoi(av[5]),thin=atoi(av[6]);double pex=atof(av[7]);int dmax=atoi(av[8]);uint64_t sd=strtoull(av[9],0,10);const char*start=av[10];
  Mx[0]=rd(dir,"Mdn.bin",N*NF*8);Mx[1]=rd(dir,"Mup.bin",N*NF*8);Vc=rd(dir,"Vc.bin",N*N*8);Vs=rd(dir,"Vs.bin",N*N*8);real*g=rd(dir,"g.bin",24);gg=g[0];g1=g[1];g2=g[2];
  for(int x=0;x<LX;x++)for(int y=0;y<LY;y++){int i=S(x,y);int a[4]={S(x+1,y),S(x-1,y),S(x,y+1),S(x,y-1)},b[4]={S(x+1,y+1),S(x+1,y-1),S(x-1,y+1),S(x-1,y-1)};memcpy(nn[i],a,16);memcpy(nnn[i],b,16);
    cdeg=0;for(int k=0;k<4;k++)cadj[i][cdeg++]=a[k];if(dmax==2){for(int k=0;k<4;k++)cadj[i][cdeg++]=b[k];cadj[i][cdeg++]=S(x+2,y);cadj[i][cdeg++]=S(x-2,y);cadj[i][cdeg++]=S(x,y+2);cadj[i][cdeg++]=S(x,y-2);}}
  cl=malloc(sizeof(int)*2*N*cdeg);for(int i=0;i<N;i++)for(int k=0;k<cdeg;k++)if(i<cadj[i][k]){cl[ncl][0]=i;cl[ncl][1]=cadj[i][k];ncl++;}
  chain*C=aligned_alloc(64,sizeof(chain)*nc);memset(C,0,sizeof(chain)*nc);
  int8_t*st=strcmp(start,"rand")?rd("",start,(size_t)nc*2*N):0;double worst=0;int fails=0;
  if(ac>11&&!strcmp(av[11],"check")){for(int c=0;c<nc;c++){memcpy(C[c].occ,st+c*2*N,2*N);if(!refresh(&C[c],0))printf("singular\n");printf("%.12f %d %.12f\n",C[c].ld[0]+C[c].ld[1]+C[c].J,C[c].sg[0]*C[c].sg[1],eloc(&C[c]));}return 0;}
  #pragma omp parallel for schedule(dynamic,1) reduction(+:fails)
  for(int c=0;c<nc;c++){seed(&C[c].r,sd*1000003ULL+c);if(st)memcpy(C[c].occ,st+c*2*N,2*N);
    do{ if(!st)for(int s=0;s<2;s++){int p[N];for(int i=0;i<N;i++)p[i]=i;for(int i=0;i<NF;i++){int j=i+below(&C[c].r,N-i),t=p[i];p[i]=p[j];p[j]=t;}memset(C[c].occ[s],0,N);for(int i=0;i<NF;i++)C[c].occ[s][p[i]]=1;}
    if(refresh(&C[c],0))break;fails++;}while(1);}
  char fn[512];snprintf(fn,512,"%s.f64",out);FILE*fo=fopen(fn,"wb");snprintf(fn,512,"%s.occ",out);FILE*fx=fopen(fn,"wb");
  int blk=32;double*buf=malloc(sizeof(double)*nc*blk*4);double t0=omp_get_wtime();
  for(int c0=burn>0?-burn:0;c0<steps*thin;){int todo;if(c0<0){todo=-c0<64?-c0:64;
      #pragma omp parallel for schedule(dynamic,1)
      for(int c=0;c<nc;c++){for(int t=0;t<todo;t++)sweep(&C[c],pex);refresh(&C[c],0);}
      c0+=todo;continue;}
    int b=(steps*thin-c0)/thin;if(b>blk)b=blk;
    #pragma omp parallel for schedule(dynamic,1) reduction(max:worst)
    for(int c=0;c<nc;c++){for(int k=0;k<b;k++){for(int t=0;t<thin;t++)sweep(&C[c],pex);double dbl=0;for(int i=0;i<N;i++)dbl+=D(&C[c],i);
        double*o=buf+4*((size_t)k*nc+c);o[0]=eloc(&C[c]);o[1]=C[c].ld[0]+C[c].ld[1]+C[c].J;o[2]=dbl;o[3]=C[c].J;}
      double dr=0;refresh(&C[c],&dr);if(dr>worst)worst=dr;}
    fwrite(buf,8,(size_t)4*b*nc,fo);fflush(fo);for(int c=0;c<nc;c++)fwrite(C[c].occ,1,2*N,fx);fflush(fx);c0+=b*thin;}
  long A=0,P=0;for(int c=0;c<nc;c++){A+=C[c].acc;P+=C[c].prop;}
  printf("wall %.1f s, acceptance %.4f, worst logpsi drift over a block %.2e, singular starts %d\n",omp_get_wtime()-t0,(double)A/P,worst,fails);
  return 0;}
