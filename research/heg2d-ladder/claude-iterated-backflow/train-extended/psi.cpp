// fast log|psi| of the repeated-backflow state (value only), same formula as state.py; batch over threads
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <cstring>
#include <algorithm>
extern "C" {
struct Par{int n,nup,K,As,Av,At,Mv,Mt,Mx,H,nl,nG,nk;double rs,L;const double*u,*ws,*wv,*wt,*P,*Q,*Pt,*Qt,*X1,*X2,*X3,*W,*b,*uh,*eta,*cv,*ct,*G,*pw,*pwb,*k;int nv,nt;const double*kv,*hm,*hv,*ht,*tw;const int*ti;};
}
static const int M=128;
static double logdet(double*A,int n,double&sg){double l=0;for(int c=0;c<n;c++){int p=c;double m=std::fabs(A[c*n+c]);for(int r=c+1;r<n;r++){double v=std::fabs(A[r*n+c]);if(v>m){m=v;p=r;}}
 if(p!=c){for(int j=0;j<n;j++)std::swap(A[p*n+j],A[c*n+j]);sg=-sg;}double d=A[c*n+c];if(d<0)sg=-sg;l+=std::log(std::fabs(d));for(int r=c+1;r<n;r++){double f=A[r*n+c]/d;double*a=A+r*n,*b=A+c*n;for(int j=c+1;j<n;j++)a[j]-=f*b[j];}}return l;}
static void one(const Par&q,const double*x,double&la,double&sg){
 int n=q.n,K=q.K,nup=q.nup;double L=q.L,Lc=L/2,iL=1/L,X[2*M],Y[2*M],h[M*32],hp[M*32];for(int i=0;i<2*n;i++)X[i]=x[i]/q.rs;double U=0;
 double Fp=2.4/std::sqrt(q.rs),Fo=1.5/std::sqrt(q.rs);
 static thread_local double pwx[M*2];
 {std::memset(pwx,0,sizeof(pwx));double C[M],S[M];for(int g=0;g<q.nG;g++){double gx=q.G[2*g],gy=q.G[2*g+1],rc=0,rs_=0;for(int i=0;i<n;i++){double a=gx*X[2*i]+gy*X[2*i+1];C[i]=std::cos(a);S[i]=std::sin(a);}for(int i=0;i<n;i++){rc+=C[i];rs_+=S[i];}
  U+=q.pw[g]*(rc*rc+rs_*rs_)/n;for(int i=0;i<n;i++){double v=(S[i]*rc-C[i]*rs_)*q.pwb[g]/n;pwx[2*i]+=v*gx;pwx[2*i+1]+=v*gy;}}}
 static thread_local double FA[M*32],FP[M*32];if(q.nv)for(int i=0;i<M*32;i++)FA[i]=FP[i]=0;int nk=q.nk;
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
   if(l==0){bool up=i<nup;double s1=0,s2=0;for(int j=0;j<nup;j++)s1+=cut[j]*std::exp(-r[j]/(up?Fp:Fo));for(int j=nup;j<n;j++)s2+=cut[j]*std::exp(-r[j]/(up?Fo:Fp));cs=up?q.rs/3*Fp*s1+q.rs*Fo*s2:q.rs*Fo*s1+q.rs/3*Fp*s2;U-=.5*cs;}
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
   if(q.nv)for(int k=0;k<nk;k++){double kx=q.k[2*k],ky=q.k[2*k+1];const double*wh=q.hm+(l*nk+k)*q.H,*v_=q.hv+(l*nk+k)*Av,*t_=q.ht+(l*nk+k)*At;FA[i*nk+k]+=dot(wh,h+i*q.H,q.H)+dot(t_,Ta,At)*(kx*kx-ky*ky)+dot(t_,Tb,At)*2*kx*ky;FP[i*nk+k]+=dot(v_,Vx,Av)*kx+dot(v_,Vy,Av)*ky;}
   if(l==0){ex+=pwx[2*i];ey+=pwx[2*i+1];}
   double s=(ex*ex+ey*ey)/.81,f=1/std::sqrt(std::sqrt(1+s*s));Y[2*i]=X[2*i]+ex*f;Y[2*i+1]=X[2*i+1]+ey*f;}
  std::memcpy(X,Y,sizeof(double)*2*n);std::memcpy(hp,h,sizeof(double)*n*q.H);}
 sg=1;la=U;
 if(!q.nv){double A[64*64];for(int sp=0;sp<2;sp++){int lo=sp?nup:0,m=sp?n-nup:nup;for(int i=0;i<m;i++){double*a=A+i*m;a[0]=1;double ph[64];for(int k=0;k<nk;k++)ph[k]=X[2*(lo+i)]*q.k[2*k]+X[2*(lo+i)+1]*q.k[2*k+1];for(int k=0;k<nk;k++)a[1+k]=std::cos(ph[k]);for(int k=0;k<nk;k++)a[1+nk+k]=std::sin(ph[k]);}la+=logdet(A,m,sg);}return;}
 // orbitals with momentum-dependent factors, and R = M^-1 N for the empty plane waves, by elimination with pivoting
 int nv=q.nv,m=nup,w=m+2*nv;static thread_local double A[64*192],R[2][64*128];
 for(int sp=0;sp<2;sp++){int lo=sp?nup:0;for(int i=0;i<m;i++){double*a=A+i*w,x0=X[2*(lo+i)],y0=X[2*(lo+i)+1];a[0]=1;double ph[64],am[64];for(int k=0;k<nk;k++){ph[k]=x0*q.k[2*k]+y0*q.k[2*k+1]+FP[(lo+i)*nk+k];am[k]=1+FA[(lo+i)*nk+k];}
   for(int k=0;k<nk;k++)a[1+k]=am[k]*std::cos(ph[k]);for(int k=0;k<nk;k++)a[1+nk+k]=am[k]*std::sin(ph[k]);for(int k=0;k<nv;k++)ph[k]=x0*q.kv[2*k]+y0*q.kv[2*k+1];for(int k=0;k<nv;k++)a[m+k]=std::cos(ph[k]);for(int k=0;k<nv;k++)a[m+nv+k]=std::sin(ph[k]);}
  for(int c=0;c<m;c++){int p=c;double b=std::fabs(A[c*w+c]);for(int r=c+1;r<m;r++){double v=std::fabs(A[r*w+c]);if(v>b){b=v;p=r;}}if(p!=c){for(int j=c;j<w;j++)std::swap(A[p*w+j],A[c*w+j]);sg=-sg;}
   double d=A[c*w+c];if(d<0)sg=-sg;la+=std::log(std::fabs(d));double*bb=A+c*w;for(int j=c;j<w;j++)bb[j]/=d;for(int r=0;r<m;r++)if(r!=c){double f=A[r*w+c];double*a=A+r*w;for(int j=c+1;j<w;j++)a[j]-=f*bb[j];}}
  for(int i=0;i<m;i++)for(int k=0;k<2*nv;k++)R[sp][i*2*nv+k]=A[i*w+m+k];}
 double co=1;for(int t=0;t<q.nt;t++)co+=q.tw[t]*R[0][q.ti[2*t]]*R[1][q.ti[2*t+1]];
 if(co<0)sg=-sg;la+=std::log(std::fabs(co));
}
extern "C" void psi(const Par*q,const double*x,long N,double*la,double*sg,int nt){std::atomic<long> c(0);auto w=[&]{for(;;){long i=c.fetch_add(4);if(i>=N)break;for(long j=i;j<std::min(N,i+4);j++)one(*q,x+j*2*q->n,la[j],sg[j]);}};std::vector<std::thread> t;for(int i=1;i<nt;i++)t.emplace_back(w);w();for(auto&a:t)a.join();}
