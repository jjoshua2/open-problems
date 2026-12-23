// Transported states of PRs 63, 56 and 55, sampled without inverting the map.
// The state is psi(y)=psi0(x) exp A(x,y(x)) with y=F(x), eight Euler steps of a pair field.
// In x the density is |psi|^2 det(dF/dx). Coordinates here are fractions of the cell side.
#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
#include <random>
#include <complex>
#include <numeric>
#include <omp.h>
namespace grad{
#define sample sample_grad
#define layer layer_grad
#include "return/native.cpp"
#undef sample
#undef layer
}
namespace value{
#include "wave/fast.cpp"
}
using std::vector;using cd=std::complex<double>;using grad::sq;
static const double PI=M_PI;
struct Pars{double t,s,rs;int nm;const double*modes;double ref;}; // ref: typical q
// // modes: rows (a,b,weight)
struct State{
  int n,u,h;double r,L,K;value::Value<2> v;grad::Gas<2> g;Pars q;vector<double> zero;int mmax=0;
  State(int n,int u,double r,double*p,Pars q):n(n),u(u),h(2*n),r(r),K(5e5/n/r/r),v(n,u,r,p),g(n,u,r,p),q(q),zero(41,0.){
    L=v.L*r;for(int m=0;m<q.nm;m++)mmax=std::max({mmax,(int)std::abs(q.modes[3*m]),(int)std::abs(q.modes[3*m+1])});}
  double base(const double*x)const{double z[grad::H];for(int j=0;j<h;j++)z[j]=x[j]*v.L;return v.val(z,2,zero.data(),nullptr);}
  // D(x), and optionally dD/dx.
  void field(const double*x,double*D,double*J)const{
    static const double beta[6]={.65,1.,1.6,2.5,4.,6.5},speed[6]={0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325};
    std::fill(D,D+h,0.);if(J)std::fill(J,J+h*h,0.);
    for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){
      double S[2][6],M[2][6],Q[2][6];
      for(int a=0;a<2;a++){double z=x[2*i+a]-x[2*k+a];z-=std::nearbyint(z);
        for(int b=0;b<6;b++){double c=4*PI*PI*n/26.*beta[b];S[a][b]=M[a][b]=Q[a][b]=0;
          for(int m=-1;m<=1;m++){double y=z+m,cy=c*y*y;if(cy>40)continue;double w=std::exp(-cy);S[a][b]+=w;M[a][b]+=w*y;Q[a][b]+=w*(1-2*c*y*y);}}}
      for(int a=0;a<2;a++){double e=0,da=0,db=0;
        for(int b=0;b<6;b++){double c=4*PI*PI*n/26.*beta[b],f=-PI/156*speed[b];
          e+=f*M[a][b]*S[1-a][b];da+=f*Q[a][b]*S[1-a][b];db-=f*2*c*M[a][b]*M[1-a][b];}
        int I=2*i+a,P=2*k+a,I2=2*i+1-a,P2=2*k+1-a;
        D[I]+=e;D[P]-=e;
        if(J){J[I*h+I]+=da;J[I*h+P]-=da;J[P*h+I]-=da;J[P*h+P]+=da;J[I*h+I2]+=db;J[I*h+P2]-=db;J[P*h+I2]-=db;J[P*h+P2]+=db;}
      }}
  }
  void flow(const double*x,double*y,double*J)const{
    vector<double> D(h),dD(J?h*h:0),T(J?h*h:0);std::copy(x,x+h,y);
    if(J){std::fill(J,J+h*h,0.);for(int j=0;j<h;j++)J[j*h+j]=1;}
    for(int s=0;s<8;s++){
      field(y,D.data(),J?dD.data():nullptr);
      if(J){std::copy(J,J+h*h,T.data());
        for(int i=0;i<h;i++)for(int k=0;k<h;k++){double a=dD[i*h+k]/8;const double*q=&T[k*h];double*o=J+i*h;for(int j=0;j<h;j++)o[j]+=a*q[j];}}
      for(int j=0;j<h;j++)y[j]+=D[j]/8;
    }}
  double radial(const double*x,double*dg)const{
    double s=0;for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){
      double a[2],c[2],dd=0;for(int d=0;d<2;d++){double z=PI*(x[2*i+d]-x[2*k+d]);a[d]=std::sin(z);c[d]=std::cos(z);dd+=a[d]*a[d];}
      double d=L/PI*std::sqrt(dd),w=((i<u)==(k<u)?1./3:1.),e=std::exp(-16*d*d/r/r);s+=w*d*e;
      if(dg){double f=w*e*(1-32*d*d/r/r)*(L/PI)*(L/PI)/d;for(int m=0;m<2;m++){double t=f*a[m]*c[m]*PI;dg[2*i+m]+=t;dg[2*k+m]-=t;}}}
    return s;}
  // A(x,y) with separate partial gradients in x and y.
  double amp(const double*x,const double*y,double*gx,double*gy)const{
    double A=radial(y,gy);vector<double> R(gx?h:0);A-=radial(x,gx?R.data():nullptr);if(gx)for(int j=0;j<h;j++)gx[j]-=R[j];
    const double al=L/(4*std::sqrt(q.t)),a1=L/(4*std::sqrt(q.s)),c0=-1.5*q.t/L,s2=2/std::sqrt(PI);
    for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){
      double d[2],z=0;for(int m=0;m<2;m++){d[m]=x[2*i+m]-x[2*k+m];d[m]-=std::nearbyint(d[m]);z+=d[m]*d[m];}
      double p=std::sqrt(z),ea=std::erf(al*p),e1=std::erf(a1*p),e3=std::erf(3.5*p);
      A+=-q.s/L*(e1-ea)/p+c0*(ea-e3)/p;
      double f=0;if(gx)f=-q.s/L*((s2*(a1*std::exp(-sq(a1*p))-al*std::exp(-sq(al*p))))-(e1-ea)/p)/p+c0*(s2*(al*std::exp(-sq(al*p))-3.5*std::exp(-sq(3.5*p)))-(ea-e3)/p)/p;
      double G[2]={f*d[0]/p,f*d[1]/p};
      for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)if(a||b){double e[2]={d[0]+a,d[1]+b},w=std::sqrt(e[0]*e[0]+e[1]*e[1]);if(w>1.8)continue;
        double E=std::erfc(3.5*w);A+=c0*E/w;if(gx){double f=c0*(-s2*3.5*std::exp(-sq(3.5*w))-E/w)/w/w;G[0]+=f*e[0];G[1]+=f*e[1];}}
      if(gx)for(int m=0;m<2;m++){gx[2*i+m]+=G[m];gx[2*k+m]-=G[m];}
    }
    int W=2*mmax+1;vector<cd> ph(n*2*W),z(n);
    for(int i=0;i<n;i++)for(int a=0;a<2;a++){cd*p=&ph[(2*i+a)*W+mmax];p[0]=1;cd e=std::polar(1.,2*PI*x[2*i+a]);for(int j=1;j<=mmax;j++){p[j]=p[j-1]*e;p[-j]=std::conj(p[j]);}}
    for(int m=0;m<q.nm;m++){int a=q.modes[3*m],b=q.modes[3*m+1];double w=q.modes[3*m+2];cd rho=0;
      for(int i=0;i<n;i++){z[i]=ph[2*i*W+mmax+a]*ph[(2*i+1)*W+mmax+b];rho+=z[i];}
      A+=w*(std::norm(rho)-n);
      if(gx)for(int i=0;i<n;i++){double t=-4*PI*w*std::imag(z[i]*std::conj(rho));gx[2*i]+=a*t;gx[2*i+1]+=b*t;}}
    vector<double> D(h),J(gx?h*h:0);field(x,D.data(),gx?J.data():nullptr);double c=-L*L/(2*q.t)/1.5;
    for(int j=0;j<h;j++){A+=c*D[j]*D[j];if(gx)for(int k=0;k<h;k++)gx[k]+=2*c*D[j]*J[j*h+k];}
    return A;}
  // In-place LU of a row-major matrix. Returns log|det| and the sign.
  static double lu(vector<double>&a,vector<int>&pv,int h,double&sg){double l=0;sg=1;pv.resize(h);
    for(int i=0;i<h;i++){int p=i;for(int j=i+1;j<h;j++)if(std::abs(a[j*h+i])>std::abs(a[p*h+i]))p=j;pv[i]=p;
      if(p!=i){sg=-sg;std::swap_ranges(&a[i*h],&a[i*h]+h,&a[p*h]);}double t=a[i*h+i];l+=std::log(std::abs(t));if(t<0)sg=-sg;
      for(int j=i+1;j<h;j++){double f=a[j*h+i]/=t;for(int k=i+1;k<h;k++)a[j*h+k]-=f*a[i*h+k];}}return l;}
  static void solve(const vector<double>&a,const vector<int>&pv,int h,double*b){
    for(int i=0;i<h;i++)std::swap(b[i],b[pv[i]]);
    for(int i=0;i<h;i++)for(int k=0;k<i;k++)b[i]-=a[i*h+k]*b[k];
    for(int i=h-1;i>=0;i--){for(int k=i+1;k<h;k++)b[i]-=a[i*h+k]*b[k];b[i]/=a[i*h+i];}}
  static void solveT(const vector<double>&a,const vector<int>&pv,int h,double*b){
    for(int i=0;i<h;i++){for(int k=0;k<i;k++)b[i]-=a[k*h+i]*b[k];b[i]/=a[i*h+i];}
    for(int i=h-1;i>=0;i--)for(int k=i+1;k<h;k++)b[i]-=a[k*h+i]*b[k];
    for(int i=h-1;i>=0;i--)std::swap(b[i],b[pv[i]]);}
  struct Full{double base,sign,A,ld,ldsign,q;vector<double>y,J,G;vector<int>pv;};
  // G is the gradient of log psi in y, in rs units; q its square.
  void full(const double*x,Full&f)const{
    f.y.resize(h);f.J.resize(h*h);f.G.assign(h,0.);flow(x,f.y.data(),f.J.data());
    vector<double> gx(h),gy(h),z(h),b(grad::H),Jc;
    f.A=amp(x,f.y.data(),gx.data(),gy.data());
    for(int j=0;j<h;j++)z[j]=x[j]*v.L;
    f.base=const_cast<grad::Gas<2>&>(g).eval(z.data(),b.data());
    for(int j=0;j<h;j++)gx[j]+=b[j]*v.L;
    f.ld=lu(f.J,f.pv,h,f.ldsign);
    solveT(f.J,f.pv,h,gx.data());f.q=0;
    for(int j=0;j<h;j++){f.G[j]=(gx[j]+gy[j])/v.L;f.q+=sq(f.G[j]);}
  }
};
// Log and sign of psi0. The differences below stay on one side of a node: their largest
// displacement is about 0.02/sqrt(q/200), the distance to the node is 1/sqrt(q).
static double signed_base(const State&s,const double*x,double&sg){
  double z[grad::H],g[grad::H];vector<double> o(6);for(int j=0;j<s.h;j++)z[j]=x[j]*s.v.L;
  const_cast<grad::Gas<2>&>(s.g).eval(z,g,o.data());sg=o[1];return o[0];}
// rec per configuration: log psi, sign, log det J, q, potential (microhartree/e), random-direction
// estimate of trace(Hessian psi)/psi, max inversion residual, sign det J, and the second
// derivative of log psi along its gradient (only for q between 1.4 and 3.1 ref). y is returned as well.
constexpr int NR=9;
static void measure(const State&s,const double*x,int dirs,std::mt19937_64&rng,double*rec,double*y,double*Gout=nullptr){
  int h=s.h;State::Full f;s.full(x,f);double sg;double l0=signed_base(s,x,sg);
  double z[grad::H];for(int j=0;j<h;j++)z[j]=f.y[j]*s.v.L;
  double V=0;{double g[grad::H];vector<double>o(6);const_cast<grad::Gas<2>&>(s.g).eval(z,g,o.data());V=1e6/s.n/s.r*o[4];}
  double tr=0,res=0;vector<double> x1(h),y1(h),d(h),e(h);
  double step=2e-3/std::sqrt(std::max(1.,f.q/200))/s.v.L;
  double hh=step/3;
  // (d^2 psi/dt^2)/psi along d, 4th-order differences.
  auto second=[&]{
    double sum=0;const double c[4]={16,16,-1,-1},t[4]={1,-1,2,-2};
    // x(y+t e) = x + t a + t^2 b + O(t^3): the first solve gives a and b, which start the others.
    vector<double> a1(d),b1(h);State::solve(f.J,f.pv,h,a1.data());for(double&v:a1)v*=hh;
    for(int a=0;a<4;a++){
      for(int j=0;j<h;j++)x1[j]=x[j]+t[a]*a1[j]+t[a]*t[a]*b1[j];
      for(int it=0;it<6;it++){s.flow(x1.data(),y1.data(),nullptr);double r=0;
        for(int j=0;j<h;j++){e[j]=f.y[j]+t[a]*hh*d[j]-y1[j];r=std::max(r,std::abs(e[j]));}
        if(r<1e-14||it==5){res=std::max(res,r);break;}
        State::solve(f.J,f.pv,h,e.data());for(int j=0;j<h;j++)x1[j]+=e[j];}
      if(a==0)for(int j=0;j<h;j++)b1[j]=x1[j]-x[j]-a1[j];
      sum+=c[a]*std::exp(s.base(x1.data())+s.amp(x1.data(),y1.data(),nullptr,nullptr)-l0-f.A);}
    return (sum-30)/(12*sq(hh*s.v.L));};
  // (d.G)^2 has mean q. Subtracting it leaves the noise of the Hessian of log psi, which is
  // small in the bulk; near a node the Hessian of psi is the quiet one, so the factor fades.
  const double fade=1/(1+sq(f.q/(4*s.q.ref)));
  for(int m=0;m<dirs;m++){double dg=0;for(int j=0;j<h;j++){d[j]=(rng()&1)?1.:-1.;dg+=d[j]*f.G[j];}
    tr+=second()-fade*(dg*dg-f.q);}
  double along=0;
  if(f.q>1.4*s.q.ref&&f.q<3.1*s.q.ref){double b=std::sqrt(double(h)/f.q);for(int j=0;j<h;j++)d[j]=b*f.G[j];along=second()/h-f.q;}
  rec[0]=f.base+f.A;rec[1]=sg;rec[2]=f.ld;rec[3]=f.q;rec[4]=V;rec[5]=dirs?tr/dirs:0;rec[6]=res;rec[7]=f.ldsign;rec[8]=along;
  if(y)std::copy(f.y.begin(),f.y.end(),y);if(Gout)std::copy(f.G.begin(),f.G.end(),Gout);}
extern "C" void probe(int n,int u,double r,double*p,double t,double sbar,int nm,double*modes,double ref,int dirs,int seed,int count,double*x,double*rec,double*y,double*G){
  #pragma omp parallel
  {State s(n,u,r,p,Pars{t,sbar,r,nm,modes,ref});
  #pragma omp for schedule(dynamic)
  for(int i=0;i<count;i++){std::seed_seq q{seed,i};std::mt19937_64 rng(q);measure(s,x+size_t(i)*s.h,dirs,rng,rec+NR*i,y+size_t(i)*s.h,G?G+size_t(i)*s.h:nullptr);}}
}
// guide>0 samples |psi|^2 (guide+K q) in y, otherwise |psi|^2. Blocks of base moves, one block test.
extern "C" void transport(int n,int u,double r,double*p,double t,double sbar,int nm,double*modes,double ref,int seed,int chains,int burn,int count,int thin,
    int moves,double s1,double guide,int dirs,double*x,double*rec,double*stat){
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<chains;i++){
    State s(n,u,r,p,Pars{t,sbar,r,nm,modes,ref});const int h=s.h;std::seed_seq sq_{seed,i};std::mt19937_64 rng(sq_),aux(seed*1000003LL+i);
    std::normal_distribution<> noise;std::uniform_real_distribution<> uni;
    vector<double> z(x+i*h,x+(i+1)*h),b,y(h);State::Full f,g;s.full(z.data(),f);
    auto target=[&](const State::Full&f){return 2*f.A+f.ld+(guide>0?std::log(guide+s.K*f.q):0.);};
    double l=s.base(z.data()),W=target(f);double na=0,nt=1e-300,ba=0,bt=1e-300;
    for(int it=-burn;it<count*thin;it++){
      b=z;double l0=l;
      // Each block is reversible for |psi0|^2: one-electron moves, or four gradient-guided
      // all-electron moves of the base (the proposal of walk.cpp, mode 2), picked at random.
      if(uni(rng)<.25)for(int m=0;m<moves;m++){y=z;int e=std::min(n-1,int(uni(rng)*n));
        for(int d=0;d<2;d++){y[2*e+d]+=s1/s.v.L*noise(rng);y[2*e+d]-=std::nearbyint(y[2*e+d]);}
        double v=s.base(y.data());nt++;if(std::log(uni(rng))<2*(v-l)){z.swap(y);l=v;na++;}}
      else{
        const double sm=.21*std::pow(30/r,.25)*std::pow(14./n,.15),cl=2./sm;vector<double> X(h),Y(h),ga(grad::H),gb(grad::H),dx(h);
        for(int j=0;j<h;j++)X[j]=z[j]*s.v.L;s.g.eval(X.data(),ga.data());
        for(int m=0;m<4;m++){
          for(int j=0;j<h;j++){dx[j]=sm*(noise(rng)+sm*std::clamp(ga[j],-cl,cl));Y[j]=remainder(X[j]+dx[j],s.v.L);}
          double v=s.g.eval(Y.data(),gb.data()),a=2*(v-l);
          for(int j=0;j<h;j++)a+=.5*(sq(dx[j]/sm-sm*std::clamp(ga[j],-cl,cl))-sq(dx[j]/sm+sm*std::clamp(gb[j],-cl,cl)));
          if(std::log(uni(rng))<a){X.swap(Y);ga.swap(gb);l=v;}}
        for(int j=0;j<h;j++)z[j]=X[j]/s.v.L;
      }
      s.full(z.data(),g);double Q=target(g);bt++;
      if(std::log(uni(rng))<Q-W){W=Q;ba++;std::swap(f,g);}else{z=b;l=l0;}
      // Small all-electron moves of many sizes, so that chains can leave the nodes (see walk.cpp).
      if(guide>0&&it>=-20)for(int m=0;m<1;m++){double c=.12*std::pow(10.,-2.5*uni(rng))/s.v.L;
        for(int j=0;j<h;j++){y[j]=z[j]+c*noise(rng);y[j]-=std::nearbyint(y[j]);}
        s.full(y.data(),g);double v=g.base,Q=target(g);
        if(std::log(uni(rng))<2*(v-l)+Q-W){z.swap(y);l=v;W=Q;std::swap(f,g);}}
      if(it>=0&&it%thin==thin-1)measure(s,z.data(),dirs,aux,rec+NR*(size_t(i)*count+it/thin),nullptr);
    }
    std::copy(z.begin(),z.end(),x+i*h);stat[2*i]=na/nt;stat[2*i+1]=ba/bt;
  }
}
