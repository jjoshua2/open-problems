// 3D cube with 7+7 electrons (upstream #51, extends #52): one pairing determinant with moved electrons and orbital modes, bounded field. Plain
// transcription of the entry's function for a scalar type S: double for the moves, full jets for the kinetic energy.
#define DIM 3
#include <type_traits>
#include "hv.hpp"
constexpr int U=N/2;
struct Par{double r,L;double b[36],v[57],c[23];int nq,npf,nG;double q[128][3];int sh[128];double wq[64];double G[64][3],W[64][4],WS[64][4];
  double extra[6];
  int ntri, tri[2112][3];
  double weight[2112];
} par;
IN void cst0(double&a,double v){a=v;} IN void cst0(J&a,double v){zero(a);a.v=v;}
IN double Log(double a){return log(fabs(a));} IN J Log(const J&a){double i=1/a.v;return fun(a,log(fabs(a.v)),i,-i*i);}
static const double WD[4]={.48,.68,.95,1.35};
template<class S> struct Loc{S s[3],f[4];};
template<class S> static void local(const S*a,const S*b,double k,int w0,int w1,Loc<S>&o){S t;zero(t);for(int d=0;d<3;d++){S e=(a[d]-b[d])*k;S h=1.-Cos(e),h2=h*h;t+=h+h2*(1/6.)+h2*h*(2/45.);o.s[d]=Sin(e)*(1.+h*(1/3.)+h2*(2/15.))*(1/k);}
  t=t*(1/(k*k));for(int w=w0;w<w1;w++)o.f[w]=Exp(t*(-1/(WD[w]*WD[w])));}
template<class S> static S capf(const S&t,double cap){double x=val(t),z=x/cap,u=z*z*z*z*z*z,b=pow(1+u,-1/6.);double f=x*b;if constexpr(std::is_same_v<S,double>)return f;else{double f1=b/(1+u),f2=-7*x*x*x*x*x/pow(cap,6)*b/((1+u)*(1+u));return fun(t,f,f1,f2);}}
template<class Q,class S> void eval(const double*x,S&out,double&sign){const Par&p=par;constexpr bool jet=!std::is_same_v<S,double>;const double k=2*M_PI/p.L,rc=p.r*p.L/2,ir=1/p.r;const double*c=p.c;
  static thread_local S X[N][3],y0[N][3],y[N][3],a1[4][2][N][3],a2[4][2][N][6];S s0;zero(s0);S fe[4][8];for(auto&u:fe)for(auto&z:u)zero(z);
  for(int i=0;i<N;i++)for(int a=0;a<3;a++){zero(X[i][a]);if constexpr(jet){X[i][a].v=x[3*i+a]*ir;X[i][a].g[a*NP+i]=1;}else X[i][a]=x[3*i+a]*ir;y0[i][a]=X[i][a];zero(y[i][a]);for(int w=0;w<4;w++)for(int h=0;h<2;h++)zero(a1[w][h][i][a]);}
  for(int w=0;w<4;w++)for(int h=0;h<2;h++)for(int i=0;i<N;i++)for(int a=0;a<6;a++)zero(a2[w][h][i][a]);
  static thread_local Loc<S> l;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int h=(i<U)==(j<U)?0:1;S d[3],r2;zero(r2);for(int a=0;a<3;a++){d[a]=X[i][a]-X[j][a];d[a]=d[a]+(-p.L*nearbyint(val(d[a])/p.L));addmul(r2,1,d[a],d[a]);}
    S ds=Sqrt(r2)*p.r;if(val(ds)<rc){S t=ds+(-rc),cut=t*t*t;auto poly=[&](const double*a,double g){double q[9];int n=0;q[n++]=a[0];if(g!=0)q[n++]=(3*rc*rc*a[0]-g)/(rc*rc*rc);for(int m=1;m<8;m++)q[n++]=a[m];S z=ds*q[n-1]+q[n-2];for(int m=n-3;m>=0;m--)z=z*ds+q[m];return cut*z;};
      s0+=poly(p.b+8*h,h?.5:.25);S e=poly(p.b+16+8*h,0);for(int a=0;a<3;a++){S m=e*d[a];axpy(y0[i][a],1,m);axpy(y0[j][a],-1,m);axpy(y[i][a],c[h],m);axpy(y[j][a],-c[h],m);}}
    local(X[i],X[j],k,0,4,l);S g;zero(g);for(int w=0;w<4;w++)axpy(g,c[2+2*w+h],l.f[w]);for(int a=0;a<3;a++){S m=g*l.s[a];axpy(y[i][a],1,m);axpy(y[j][a],-1,m);}
    S s2;zero(s2);for(int a=0;a<3;a++)addmul(s2,1,l.s[a],l.s[a]);S T[6]={l.s[0]*l.s[0]-s2*(1/3.),l.s[1]*l.s[1]-s2*(1/3.),l.s[2]*l.s[2]-s2*(1/3.),l.s[0]*l.s[1],l.s[0]*l.s[2],l.s[1]*l.s[2]};
    for(int w=0;w<4;w++){fe[w][h]+=l.f[w];S f2=l.f[w]*l.f[w],fs=f2*s2;axpy(fe[w][2+h],-2,fs);axpy(fe[w][5+h],-4/3.,fs*s2);
      for(int a=0;a<3;a++){S m=l.f[w]*l.s[a];axpy(a1[w][h][i][a],1,m);axpy(a1[w][h][j][a],-1,m);}for(int a=0;a<6;a++){S m=l.f[w]*T[a];axpy(a2[w][h][i][a],1,m);axpy(a2[w][h][j][a],1,m);}}}
  for(int w=0;w<4;w++)for(int i=0;i<N;i++){for(int a=0;a<3;a++){for(int h=0;h<2;h++)addmul(fe[w][2+h],1,a1[w][h][i][a],a1[w][h][i][a]);addmul(fe[w][4],2,a1[w][0][i][a],a1[w][1][i][a]);}
    for(int a=0;a<6;a++){double q=a<3?1:2;for(int h=0;h<2;h++)addmul(fe[w][5+h],q,a2[w][h][i][a],a2[w][h][i][a]);addmul(fe[w][7],2*q,a2[w][0][i][a],a2[w][1][i][a]);}}
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int h=(i<U)==(j<U)?0:1;local(y0[i],y0[j],k,1,3,l);S g=l.f[1]*c[10+h]+l.f[2]*c[12+h];for(int a=0;a<3;a++){S m=g*l.s[a];axpy(y[i][a],1,m);axpy(y[j][a],-1,m);}}
  static thread_local S co[N][3][6],si[N][3][6]; // cos and sin of m k x
  for(int i=0;i<N;i++)for(int a=0;a<3;a++){cst0(co[i][a][0],1);zero(si[i][a][0]);S e=X[i][a]*k;co[i][a][1]=Cos(e);si[i][a][1]=Sin(e);for(int m=2;m<4;m++){co[i][a][m]=co[i][a][m-1]*co[i][a][1]-si[i][a][m-1]*si[i][a][1];si[i][a][m]=co[i][a][m-1]*si[i][a][1]+si[i][a][m-1]*co[i][a][1];}}
  for(int t=0;t<2;t++)for(int a=0;a<3;a++){S C,Z;zero(C);zero(Z);auto e=[&](int i){return t==0&&i>=U?-1.:1.;};for(int i=0;i<N;i++){axpy(C,e(i),co[i][a][1]);axpy(Z,e(i),si[i][a][1]);}for(int i=0;i<N;i++){addmul(y[i][a],c[17+t]*k*e(i),si[i][a][1],C);addmul(y[i][a],-c[17+t]*k*e(i),co[i][a][1],Z);}}
  for(int i=0;i<N;i++)for(int a=0;a<3;a++)y[i][a]+=y0[i][a];
  auto wave=[&](int i,const double*q,S&C,S&Z){C=co[i][0][abs((int)q[0])];Z=si[i][0][abs((int)q[0])]*(q[0]<0?-1.:1.);for(int a=1;a<3;a++){int m=abs((int)q[a]);if(!m)continue;S s=si[i][a][m]*(q[a]<0?-1.:1.);S C2=C*co[i][a][m]-Z*s;Z=C*s+Z*co[i][a][m];C=C2;}};
  // The negative half of each star has the conjugate density. Keep
  // charge and spin separately for the two types of closed triangles.
  static thread_local S rho[512], imag[512];
  S pw[12],sp[12];for(int s=0;s<12;s++){zero(pw[s]);zero(sp[s]);}bool seen[12]={};
  for(int q=0;q<p.nq;q++){S A[2],B[2];for(int h=0;h<2;h++){zero(A[h]);zero(B[h]);}S cs[N], sn[N];
    for(int i=0;i<N;i++){
      wave(i,p.q[q],cs[i],sn[i]);
      A[i>=U]+=cs[i]; B[i>=U]+=sn[i];
    }
    int sh=p.sh[q];
    int shell=sh==1 ? 0 : sh==2 ? 1 : sh==4 ? 2 : -1; // squared lengths 2,3,5
    for(int spin=0;spin<2;spin++){
      int r=q+spin*128;
      rho[r]=spin ? A[0]-A[1] : A[0]+A[1];
      imag[r]=spin ? B[0]-B[1] : B[0]+B[1];
      rho[r+256]=rho[r];
      imag[r+256]=imag[r]*(-1.);
      if(shell<0) continue;
      double scale=k*p.extra[shell+(spin?0:3)];
      for(int i=0;i<N;i++){
        S flow=sn[i]*rho[r]-cs[i]*imag[r];
        double w=spin && i>=U ? -scale : scale;
        for(int a=0;a<3;a++) if(p.q[q][a]!=0) axpy(y[i][a],w*p.q[q][a],flow);
      }
    }
    S u=A[0]+A[1],v=A[0]-A[1];int s=p.sh[q];addmul(pw[s],1,u,u);addmul(sp[s],1,v,v);u=B[0]+B[1];v=B[0]-B[1];addmul(pw[s],1,u,u);addmul(sp[s],1,v,v);pw[s]=pw[s]+(-double(N));sp[s]=sp[s]+(-double(N));}(void)seen;
  static thread_local S re[N][4],im[N][4];for(int i=0;i<N;i++)for(int o=0;o<4;o++){cst0(re[i][o],1);zero(im[i][o]);}
  for(int g=0;g<p.nG;g++){static thread_local S C[N],Z[N];S cc,cz,sc,sz;zero(cc);zero(cz);zero(sc);zero(sz);for(int i=0;i<N;i++){wave(i,p.G[g],C[i],Z[i]);double e=i<U?1:-1;cc+=C[i];cz+=Z[i];axpy(sc,e,C[i]);axpy(sz,e,Z[i]);}
    for(int i=0;i<N;i++){double e=i<U?1:-1;S cr=C[i]*cc+Z[i]*cz+(-1.),ci=Z[i]*cc-C[i]*cz,sr=(C[i]*sc+Z[i]*sz)*e+(-1.),sm=(Z[i]*sc-C[i]*sz)*e;for(int o=0;o<4;o++){if(p.W[g][o]!=0){axpy(re[i][o],p.W[g][o],cr);axpy(im[i][o],p.W[g][o],ci);}if(p.WS[g][o]!=0){axpy(re[i][o],p.WS[g][o],sr);axpy(im[i][o],p.WS[g][o],sm);}}}}
  static thread_local S M[U][U];for(int i=0;i<U;i++)for(int j=0;j<U;j++)M[i][j]=re[i][0]*re[U+j][0];
  for(int q=0;q<p.npf;q++){static thread_local S A[N],B[N];for(int i=0;i<N;i++){S ph=(y[i][0]*p.q[q][0]+y[i][1]*p.q[q][1]+y[i][2]*p.q[q][2])*k;S C=Cos(ph),Z=Sin(ph);if(q<3){A[i]=C*re[i][q+1]-Z*im[i][q+1];B[i]=Z*re[i][q+1]+C*im[i][q+1];}else{A[i]=C;B[i]=Z;}}
    for(int i=0;i<U;i++)for(int j=0;j<U;j++){addmul(M[i][j],p.wq[q],A[i],A[U+j]);addmul(M[i][j],p.wq[q],B[i],B[U+j]);}}
  sign=1;int pv[U];for(int i=0;i<U;i++)pv[i]=i;for(int c1=0;c1<U;c1++){int b=c1;for(int i=c1+1;i<U;i++)if(fabs(val(M[pv[i]][c1]))>fabs(val(M[pv[b]][c1])))b=i;if(b!=c1){std::swap(pv[b],pv[c1]);sign=-sign;}S*R=M[pv[c1]];if(val(R[c1])<0)sign=-sign;s0+=Log(R[c1]);
    S iv=Inv(R[c1]);for(int i=c1+1;i<U;i++){S*T=M[pv[i]];S f=T[c1]*iv;for(int j=c1+1;j<U;j++)addmul(T[j],-1,f,R[j]);}}
  s0=s0+(-(U-1)*log(2.));for(int s=0;s<4;s++)axpy(s0,p.b[32+s],pw[s]);
  S t;cst0(t,p.v[56]);for(int w=0;w<4;w++)for(int f=0;f<8;f++)axpy(t,p.v[8*w+f],fe[w][f]);for(int s=0;s<12;s++){axpy(t,p.v[32+s],pw[s]);axpy(t,p.v[44+s],sp[s]);}
  for(int a=0;a<p.ntri;a++){
    int i=p.tri[a][0], j=p.tri[a][1], l=p.tri[a][2];
    S real=rho[j]*rho[l]-imag[j]*imag[l];
    S im23=rho[j]*imag[l]+imag[j]*rho[l];
    addmul(t,p.weight[a],rho[i],real);
    addmul(t,-p.weight[a],imag[i],im23);
  }
  out=s0+capf(t,6.);if constexpr(jet){out.l*=ir*ir;LP out.g[q]*=ir;}}
static void kvinit(){}
#include "drive.hpp"
