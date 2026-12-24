// fast log|psi| of the repeated-backflow state (value only), same formula as state.py; batch over threads
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <cstring>
#include <algorithm>
extern "C" {
struct Par{int n,nup,K,As,Av,At,Mv,Mt,Mx,H,nl,nG,nk,pair;double rs,L;const double*u,*ws,*wv,*wt,*P,*Q,*Pt,*Qt,*X1,*X2,*X3,*W,*b,*uh,*eta,*cv,*ct,*G,*pw,*pwb,*sw,*swb,*k,*f0,*f2,*e0,*e2;int nK,nm;const double*Ks,*T;const int*mem;int nb,nq,nl0,nl1;const int*law;const double*wl,*Fl;double gd[2];};
// law of all lifts: nl0 and nl1 replacements of either spin (empty wave, occupied wave, transfer, sign), their weights for each of nb times, and the strength per time and transfer
}
static const int M=128;
static double logdet(double*A,int n,double&sg){double l=0;for(int c=0;c<n;c++){int p=c;double m=std::fabs(A[c*n+c]);for(int r=c+1;r<n;r++){double v=std::fabs(A[r*n+c]);if(v>m){m=v;p=r;}}
 if(p!=c){for(int j=0;j<n;j++)std::swap(A[p*n+j],A[c*n+j]);sg=-sg;}double d=A[c*n+c];if(d<0)sg=-sg;l+=std::log(std::fabs(d));for(int r=c+1;r<n;r++){double f=A[r*n+c]/d;double*a=A+r*n,*b=A+c*n;for(int j=c+1;j<n;j++)a[j]-=f*b[j];}}return l;}
// log|det| and inverse by elimination with row pivoting; A is replaced by its inverse
static double inverse(double*A,int n,double&sg){int piv[M];double l=0;for(int c=0;c<n;c++){int p=c;double m=std::fabs(A[c*n+c]);for(int r=c+1;r<n;r++){double v=std::fabs(A[r*n+c]);if(v>m){m=v;p=r;}}piv[c]=p;
 if(p!=c){for(int j=0;j<n;j++)std::swap(A[p*n+j],A[c*n+j]);sg=-sg;}double d=A[c*n+c];if(d<0)sg=-sg;l+=std::log(std::fabs(d));d=1/d;A[c*n+c]=1;for(int j=0;j<n;j++)A[c*n+j]*=d;
 for(int r=0;r<n;r++)if(r!=c){double f=A[r*n+c];A[r*n+c]=0;double*a=A+r*n,*b=A+c*n;for(int j=0;j<n;j++)a[j]-=f*b[j];}}
 for(int c=n-1;c>=0;c--)if(piv[c]!=c)for(int r=0;r<n;r++)std::swap(A[r*n+c],A[r*n+piv[c]]);return l;}
static void one(const Par&q,const double*x,double&la,double&sg){
 int n=q.n,K=q.K,nup=q.nup;double L=q.L,Lc=L/2,iL=1/L,X[2*M],Y[2*M],h[M*32],hp[M*32];for(int i=0;i<2*n;i++)X[i]=x[i]/q.rs;double U=0;
 double Fp=2.4/std::sqrt(q.rs),Fo=1.5/std::sqrt(q.rs);
 static thread_local double pwx[M*2];
 {std::memset(pwx,0,sizeof(pwx));double C[M],S[M];for(int g=0;g<q.nG;g++){double gx=q.G[2*g],gy=q.G[2*g+1],rc=0,rs_=0;for(int i=0;i<n;i++){double a=gx*X[2*i]+gy*X[2*i+1];C[i]=std::cos(a);S[i]=std::sin(a);}for(int i=0;i<n;i++){rc+=C[i];rs_+=S[i];}
  U+=q.pw[g]*(rc*rc+rs_*rs_)/n;for(int i=0;i<n;i++){double v=(S[i]*rc-C[i]*rs_)*q.pwb[g]/n;pwx[2*i]+=v*gx;pwx[2*i+1]+=v*gy;}
  rc=rs_=0;for(int i=0;i<n;i++){double z=i<nup?1:-1;rc+=z*C[i];rs_+=z*S[i];}  // the same for the spin density
  U+=q.sw[g]*(rc*rc+rs_*rs_)/n;for(int i=0;i<n;i++){double v=(i<nup?1:-1)*(S[i]*rc-C[i]*rs_)*q.swb[g]/n;pwx[2*i]+=v*gx;pwx[2*i+1]+=v*gy;}}}
 for(int l=0;l<q.nl;l++){
  const double*u=q.u+l*2*K,*ws=q.ws+l*2*K*q.As,*wv=q.wv+l*2*K*q.Av,*wt=q.wt+l*2*K*q.At,*eta=q.eta+l*2*K;int As=q.As,Av=q.Av,At=q.At;
  const double*P=q.P+l*q.Mv*Av,*Q=q.Q+l*q.Mv*Av,*Pt=q.Pt+l*q.Mt*At,*Qt=q.Qt+l*q.Mt*At,*X1=q.X1+l*q.Mx*Av,*X2=q.X2+l*q.Mx*Av,*X3=q.X3+l*q.Mx*At,*b=q.b+l*q.H,*uh=q.uh+l*q.H,*cv=q.cv+l*Av*q.H,*ct=q.ct+l*Av*At;
  int nin=As+q.Mv+q.Mt+q.Mx,ninT=nin+q.H;const double*W=q.W+l*q.H*ninT;
  alignas(64) double xs[M],ys[M];for(int j=0;j<n;j++){xs[j]=X[2*j];ys[j]=X[2*j+1];}
  double ck[32];for(int k=0;k<K;k++)ck[k]=std::exp(-(.7*k)*(.7*k)/.72);
  for(int i=0;i<n;i++){
   alignas(64) double dx[M],dy[M],r[M],cut[M],env[M],qq[M],qi[M],a[M],ai[M],T1[M],T2[M];double sums[2][5][32]={};double cs=0;
   for(int j=0;j<n;j++){double e=xs[i]-xs[j],f=ys[i]-ys[j];e-=L*std::nearbyint(e*iL);f-=L*std::nearbyint(f*iL);double r2=e*e+f*f;r2=(j==i)?1.:r2;double c=std::max(1-r2/(Lc*Lc),0.);c=c*c*c;c=(j==i)?0.:c;dx[j]=e;dy[j]=f;r[j]=std::sqrt(r2);cut[j]=c;T1[j]=e*e-f*f;T2[j]=2*e*f;}
   for(int j=0;j<n;j++){env[j]=cut[j]*std::exp(-r[j]*r[j]/.72);qq[j]=std::exp(r[j]*(.7/.36));}
   for(int j=0;j<n;j++){qi[j]=1/qq[j];a[j]=1;ai[j]=1;}
   if(l==0){bool up=i<nup;double s1=0,s2=0;for(int j=0;j<nup;j++)s1+=cut[j]*std::exp(-r[j]/(up?Fp:Fo));for(int j=nup;j<n;j++)s2+=cut[j]*std::exp(-r[j]/(up?Fo:Fp));cs=up?q.rs/3*Fp*s1+q.rs*Fo*s2:q.rs*Fo*s1+q.rs/3*Fp*s2;U-=.5*cs;
    if(q.gd[0]!=0){double s=0,s2=0;for(int j=0;j<n;j++){double t=j==i?0.:std::max(1-r[j]*r[j]/(q.gd[1]*q.gd[1]),0.);t*=t;t*=t;s+=t;s2+=t*t;}U-=q.gd[0]*(s*s-s2);}}
   for(int k=0;k<K;k++){for(int h_=0;h_<2;h_++){int lo=h_?nup:0,hi=h_?n:nup;double s=0,vx=0,vy=0,ta=0,tb=0;for(int j=lo;j<hi;j++){double B=env[j]*(a[j]+ai[j]);s+=B;vx+=B*dx[j];vy+=B*dy[j];ta+=B*T1[j];tb+=B*T2[j];}
     int c=(h_==(i>=nup))?0:1;sums[c][0][k]=s*ck[k];sums[c][1][k]=vx*ck[k];sums[c][2][k]=vy*ck[k];sums[c][3][k]=ta*ck[k];sums[c][4][k]=tb*ck[k];}
    for(int j=0;j<n;j++){a[j]*=qq[j];ai[j]*=qi[j];}}
   double z[96]={},Vx[32]={},Vy[32]={},Ta[32]={},Tb[32]={},ex=0,ey=0;
   for(int c=0;c<2;c++)for(int k=0;k<K;k++){double*w=nullptr;(void)w;U+=.5*sums[c][0][k]*u[c*K+k];ex+=sums[c][1][k]*eta[c*K+k];ey+=sums[c][2][k]*eta[c*K+k];
    for(int m=0;m<As;m++)z[m]+=sums[c][0][k]*ws[(c*K+k)*As+m];for(int m=0;m<Av;m++){Vx[m]+=sums[c][1][k]*wv[(c*K+k)*Av+m];Vy[m]+=sums[c][2][k]*wv[(c*K+k)*Av+m];}for(int m=0;m<At;m++){Ta[m]+=sums[c][3][k]*wt[(c*K+k)*At+m];Tb[m]+=sums[c][4][k]*wt[(c*K+k)*At+m];}}
   auto dot=[&](const double*w,const double*v,int m){double s=0;for(int t=0;t<m;t++)s+=w[t]*v[t];return s;};
   for(int m=0;m<q.Mv;m++)z[As+m]=dot(P+m*Av,Vx,Av)*dot(Q+m*Av,Vx,Av)+dot(P+m*Av,Vy,Av)*dot(Q+m*Av,Vy,Av);
   for(int m=0;m<q.Mt;m++)z[As+q.Mv+m]=dot(Pt+m*At,Ta,At)*dot(Qt+m*At,Ta,At)+dot(Pt+m*At,Tb,At)*dot(Qt+m*At,Tb,At);
   for(int m=0;m<q.Mx;m++){double ax=dot(X1+m*Av,Vx,Av),ay=dot(X1+m*Av,Vy,Av),bx=dot(X2+m*Av,Vx,Av),by=dot(X2+m*Av,Vy,Av);z[As+q.Mv+q.Mt+m]=dot(X3+m*At,Ta,At)*(ax*bx-ay*by)+dot(X3+m*At,Tb,At)*(ax*by+ay*bx);}
   if(l)for(int m=0;m<q.H;m++)z[nin+m]=hp[i*q.H+m];
   for(int m=0;m<q.H;m++){double t=std::tanh(dot(W+m*ninT,z,l?ninT:nin)+b[m]);h[i*q.H+m]=t;U+=t*uh[m];}
   for(int v=0;v<Av;v++){double g=dot(cv+v*q.H,h+i*q.H,q.H),t1=dot(ct+v*At,Ta,At),t2=dot(ct+v*At,Tb,At);ex+=(g+t1)*Vx[v]+t2*Vy[v];ey+=(g-t1)*Vy[v]+t2*Vx[v];}
   if(l==0){ex+=pwx[2*i];ey+=pwx[2*i+1];}
   double s=(ex*ex+ey*ey)/.81,f=1/std::sqrt(std::sqrt(1+s*s));Y[2*i]=X[2*i]+ex*f;Y[2*i+1]=X[2*i+1]+ey*f;}
  std::memcpy(X,Y,sizeof(double)*2*n);std::memcpy(hp,h,sizeof(double)*n*q.H);}
 sg=1;la=U;static thread_local double A[M*M];alignas(64) double F[M][5];static thread_local std::vector<double> PP;if(q.nK)PP.assign(2*q.nK*64*2,0.);
 for(int sp=0;sp<2;sp++){int lo=sp?nup:0,m=sp?n-nup:nup,nk=q.nk;static thread_local double cs[M][M/2],sn[M][M/2];for(int i=0;i<m;i++){double*a=A+i*m;a[0]=1;for(int k=0;k<nk;k++){double t=X[2*(lo+i)]*q.k[2*k]+X[2*(lo+i)+1]*q.k[2*k+1];cs[i][k]=a[1+k]=std::cos(t);sn[i][k]=a[1+nk+k]=std::sin(t);}}
  if(!q.pair){la+=logdet(A,m,sg);continue;}
  la+=inverse(A,m,sg);
  for(int i=0;i<m;i++){double f[5]={};for(int k=0;k<nk;k++){double x_=q.k[2*k],y_=q.k[2*k+1],c1=A[(1+k)*m+i],s1=A[(1+nk+k)*m+i],g=cs[i][k]*s1-sn[i][k]*c1,h_=-(cs[i][k]*c1+sn[i][k]*s1);f[0]+=x_*g;f[1]+=y_*g;f[2]+=x_*x_*h_;f[3]+=x_*y_*h_;f[4]+=y_*y_*h_;}for(int t=0;t<5;t++)F[lo+i][t]=f[t];}
  // amplitudes of the determinant with an occupied wave (columns: 0, +k, -k) replaced by an empty wave K
  if(q.nK)for(int g=0;g<q.nK;g++){double*re=&PP[(sp*q.nK+g)*128],*im=re+64,c[64],d[64];for(int i=0;i<m;i++){double t=X[2*(lo+i)]*q.Ks[2*g]+X[2*(lo+i)+1]*q.Ks[2*g+1];c[i]=std::cos(t);d[i]=std::sin(t);}
   {double u=0,v=0;for(int i=0;i<m;i++){u+=c[i]*A[i];v+=d[i]*A[i];}re[0]=u;im[0]=v;}
   for(int k=0;k<nk;k++){double cr=0,ci=0,sr=0,si=0;const double*p=A+(1+k)*m,*r=A+(1+nk+k)*m;for(int i=0;i<m;i++){cr+=c[i]*p[i];ci+=d[i]*p[i];sr+=c[i]*r[i];si+=d[i]*r[i];}
    re[1+k]=.5*(cr+si);im[1+k]=.5*(ci-sr);re[1+nk+k]=.5*(cr-si);im[1+nk+k]=.5*(ci+sr);}}}
 if(q.pair){double O=0,ck[32];for(int k=0;k<K;k++)ck[k]=std::exp(-(.7*k)*(.7*k)/.72);
  for(int i=0;i<nup;i++)for(int j=nup;j<n;j++){double dx=(x[2*i]-x[2*j])/q.rs,dy=(x[2*i+1]-x[2*j+1])/q.rs;dx-=L*std::nearbyint(dx*iL);dy-=L*std::nearbyint(dy*iL);double r2=dx*dx+dy*dy,c=1-r2/(Lc*Lc);if(c<=0)continue;
   double env=c*c*c*std::exp(-r2/.72),e=std::exp(std::sqrt(r2)*(.7/.36)),ei=1/e,a=1,b=1,w[4]={};for(int k=0;k<K;k++){double B=env*(a+b)*ck[k];w[0]+=B*q.f0[k];w[1]+=B*q.f2[k];w[2]+=B*q.e0[k];w[3]+=B*q.e2[k];a*=e;b*=ei;}
   double h_=-std::expm1(-r2/.25)/r2,*u=F[i],*v=F[j],dot=u[0]*v[0]+u[1]*v[1],al=(dx*u[0]+dy*u[1])*(dx*v[0]+dy*v[1]),xx=u[2]+v[2],xy=u[3]+v[3],yy=u[4]+v[4];
   O+=w[0]*dot+w[1]*h_*(al-.5*r2*dot)+w[2]*(xx+yy)+w[3]*h_*(dx*dx*xx+2*dx*dy*xy+dy*dy*yy-.5*r2*(xx+yy));}
  for(int m=0;m<q.nm;m++){const int*e=q.mem+6*m;const double*a=&PP[(e[0]*q.nK+e[1])*128],*b=&PP[(e[3]*q.nK+e[4])*128];int k=e[2],l=e[5];double v=a[k]*b[l]-a[64+k]*b[64+l];O+=q.T[m]*v;}
  if(q.nb){static thread_local std::vector<double> past;const int Nq=q.nb*q.nq;past.assign(4*Nq,0.);
   for(int sp=0,o=0;sp<2;o=q.nl0,sp++)for(int e=0;e<(sp?q.nl1:q.nl0);e++){const int*w=q.law+4*(o+e);const double*a=&PP[(sp*q.nK+w[0])*128],v=a[w[1]],y=w[3]*a[64+w[1]];
     for(int t=0;t<q.nb;t++){double c=q.wl[(o+e)*q.nb+t],*b=&past[2*(sp*Nq+t*q.nq+w[2])];b[0]+=c*v;b[1]+=c*y;}}
   for(int t=0;t<Nq;t++)O+=q.Fl[t]*(past[2*t]*past[2*(Nq+t)]+past[2*t+1]*past[2*(Nq+t)+1]);}
  O+=1;if(O<0)sg=-sg;la+=std::log(std::fabs(O));}
}
extern "C" void psi(const Par*q,const double*x,long N,double*la,double*sg,int nt){std::atomic<long> c(0);auto w=[&]{for(;;){long i=c.fetch_add(4);if(i>=N)break;for(long j=i;j<std::min(N,i+4);j++)one(*q,x+j*2*q->n,la[j],sg[j]);}};std::vector<std::thread> t;for(int i=1;i<nt;i++)t.emplace_back(w);w();for(auto&a:t)a.join();}
