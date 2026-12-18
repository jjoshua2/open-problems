// Value-only path. Each unordered pair supplies both ends of the field.
#include "../return/large.cpp"
#include <omp.h>
template<int D> struct Value:Gas<D>{
 using Gas<D>::Gas;
 double val(const double*x,int order,const double*c,const double*sp) const {
  int n=this->n,u=this->u;
  double L=this->L,k=this->k,rc=this->rc;
  double J=0,y[H],z[D==3?14:M][4][2][D==3?12:5]={},a=c[40];
  const double *extra=(D==3 && (order==7||order==8))?c+41:nullptr;
  double res=extra?extra[46]:0.;
  constexpr int R=D==2?5:3;
  copy(x,x+n*D,y);
  double widths[4]={.48,.68,.95,1.35};
  C ph[M][D][9];
  for(int i=0;i<n;i++)for(int d=0;d<D;d++){
    C*q=ph[i][d]+4;q[0]=1;q[1]=polar(1.,k*x[i*D+d]);
    for(int j=2;j<=4;j++)q[j]=q[j-1]*q[1];
    for(int j=1;j<=4;j++)q[-j]=conj(q[j]);
  }
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    int b=(i<u)!=(j<u);
    double r2=0,t=0,d[D],s[D],ss=0;
    for(int h=0;h<D;h++){
      double dx=x[i*D+h]-x[j*D+h];d[h]=dx-L*nearbyint(dx/L);r2+=sq(d[h]);
      C w=ph[i][h][5]*ph[j][h][3];double v=1-w.real();
      if(order>=6){t+=v*(1+v*(1./6+v*(2./45)));s[h]=w.imag()*(1+v*(1./3+v*(2./15)))/k;}
      else {t+=v;s[h]=w.imag()/k;}
      ss+=sq(s[h]);
    }
    if(r2<rc*rc){
      double r=sqrt(r2),v=pow(r-rc,3),P=0,Q=0;
      for(int h=8;h>=0;h--){P=P*r+this->f[b][0][h];Q=Q*r+this->f[b][1][h];}
      J+=v*P;
      for(int h=0;h<D;h++){double e=d[h]*v*Q;y[D*i+h]+=e;y[D*j+h]-=e;}
    }
    t/=k*k;
    for(int l=0;l<4;l++){
      double g=exp(-t/sq(widths[l]));
      auto w=c+8*l;
      a+=w[b]*g-2*sq(g)*(w[2+b]*ss+(D==2?.5*w[5+b]*sq(ss):0.));
      auto p=z[i][l][b],q=z[j][l][b];
      for(int h=0;h<D;h++){double e=s[h]*g;p[h]+=e;q[h]-=e;}
      if constexpr(D==3){
        if(extra){
          auto t=extra+8*l;
          res+=t[b]*g-2*sq(g)*(t[2+b]*ss+2./3*t[5+b]*sq(ss));
          for(int m=0;m<3;m++)for(int j2=0;j2<3;j2++){
            double v=g*(s[m]*s[j2]-(m==j2?ss/3:0));
            p[3+3*m+j2]+=v;q[3+3*m+j2]+=v;
          }
        }
      }
      if constexpr(D==2){
        double v=g*.5*(sq(s[0])-sq(s[1])),e=g*s[0]*s[1];
        p[2]+=v;q[2]+=v;p[3]+=e;q[3]+=e;
      }
    }
  }
  for(int i=0;i<n;i++)for(int l=0;l<4;l++){
    if constexpr(D==3)if(extra)for(int h=0;h<12;h++){
      double p=z[i][l][0][h],q=z[i][l][1][h];auto w=extra+8*l+(h>=3?5:2);
      res+=w[0]*p*p+w[1]*q*q+2*w[2]*p*q;
    }
    for(int h=0;h<(D==2?4:R);h++){
      double p=z[i][l][0][h],q=z[i][l][1][h];bool tensor=h>=D;
      auto w=c+8*l+(tensor?5:2);
      a+=(tensor?2:1)*(w[0]*p*p+w[1]*q*q+2*w[2]*p*q);
    }
  }
  int idx=-1,prev=0;
  double spec=0;
  for(auto &w:this->waves){
    if(w.m>(D==2?13:4)&&(!sp||w.m*k*k>36)) break;
    if(prev!=w.m){idx++;prev=w.m;}
    C r=0,spin=0;
    for(int i=0;i<n;i++){
      C e=ph[i][0][4+w.a[0]]*ph[i][1][4+w.a[1]];
      if(D==3)e*=ph[i][2][4+w.a[2]];
      r+=e;
      if(order==8)spin+=(i<u?e:-e);
    }
    double q=norm(r)-n;
    if(idx<(D==2?8:4)){J+=this->p[idx]*q;a+=c[32+idx]*q;}
    if(extra&&idx<12)res+=extra[32+idx]*q;
    if(order==8){if(idx<12)res+=sp[idx]*(norm(spin)-n);}
    else if(sp)spec+=sp[1+w.m]*q;
  }
  if(order!=8&&sp)J+=tanh(sp[0]*(spec-sp[1]));
  if(order!=8)J+=order==0?tanh(a):a*pow(1+pow(a/1.5,6),-1./6);
  for(int off:{0,u}){
    int m=off==0?u:n-u;if(!m)continue;
    double W[M][M];
    for(int i=0;i<m;i++){
      W[i][0]=1;
      for(int j=0;j<m/2;j++){
        double v=0;for(int h=0;h<D;h++)v+=y[(i+off)*D+h]*this->waves[j].k[h];
        W[i][2*j+1]=cos(v);W[i][2*j+2]=sin(v);
      }
    }
    for(int i=0;i<m;i++){
      int q=i;for(int j=i+1;j<m;j++)if(abs(W[j][i])>abs(W[q][i]))q=j;
      if(q!=i)swap_ranges(W[i]+i,W[i]+m,W[q]+i);
      double t=W[i][i];if(!t)return -INFINITY;J+=log(abs(t));
      for(int j=i+1;j<m;j++){double f=W[j][i]/t;for(int h=i+1;h<m;h++)W[j][h]-=f*W[i][h];}
    }
  }
  if(order==8)J+=res*pow(1+pow(res/6.,6),-1./6);
  else if(extra){
    res+=extra[44]*a*pow(1+pow(a/1.5,6),-1./6)+extra[45]*tanh(sp[0]*(spec-sp[1]));
    J+=res*pow(1+pow(res/1.5,6),-1./6);
  }
  return J;
 }
};
template<int D> void batch(int n,int u,double r,double*p,int o,double*c,double*s,int m,double*x,double*out){
 Value<D>g(n,u,r,p);
 #pragma omp parallel for
 for(int j=0;j<m;j++)out[j]=g.val(x+j*n*D,o,c,s);
}
extern "C" void fast(int d,int n,int u,double r,double*p,int o,double*c,double*s,int m,double*x,double*out){
 (d==2?batch<2>:batch<3>)(n,u,r,p,o,c,s,m,x,out);
}
extern "C" void walk(double r,double*p,int o,double*c,double*s,int seed,int chains,int burn,int thin,int count,double*out,double*stats){
 Value<3>g(14,7,r,p);
 constexpr int h=42;
 double step=.3*cbrt(4*pi/3);
 vector<mt19937_64> rng;
 for(int i=0;i<chains;i++)rng.emplace_back(seed+i);
 vector<array<double,h>> x(chains);
 vector<double> old(chains);
 vector<int> accepts(chains);
 for(int i=0;i<chains;i++){
  for(auto &a:x[i])a=(generate_canonical<double,53>(rng[i])-.5)*g.L;
  old[i]=g.val(x[i].data(),o,c,s);
 }
 for(int offset=-burn;offset<count*thin;){
   int block=offset<0?50:count*thin;
   #pragma omp parallel for
   for(int i=0;i<chains;i++){
     normal_distribution<> noise;
     int acc=0;
     for(int it=0;it<block;it++){
       double y[h];
       for(int j=0;j<h;j++)y[j]=remainder(x[i][j]+step*noise(rng[i]),g.L);
       double z=g.val(y,o,c,s);
       if(log(generate_canonical<double,53>(rng[i]))<2*(z-old[i])){
          copy(y,y+h,x[i].begin());old[i]=z;acc++;
       }
       if(offset>=0&&(it+1)%thin==0)copy(x[i].begin(),x[i].end(),out+(i*count+it/thin)*h);
     }
     accepts[i]=acc;
   }
   double acc=accumulate(accepts.begin(),accepts.end(),0.)/chains/block;
   if(offset<0)step*=exp(acc-.5);
   else{stats[0]=step;stats[1]=acc;}
   offset+=block;
 }
}
// Fixed symmetric all-electron Metropolis kernel for a stationarity check.
extern "C" void refresh(int n,int u,double r,double*p,int o,double*c,int seed,int rows,int steps,double size,double*x,double*rate){
 Value<2>g(n,u,r,p);
 #pragma omp parallel for
 for(int i=0;i<rows;i++){
   auto z=x+2*n*i;
   double ell=g.val(z,o,c,nullptr),v[H];
   normal_distribution<> noise;
   mt19937_64 rng(seed+i);int count=0;
   for(int t=0;t<steps;t++){
     for(int j=0;j<2*n;j++)v[j]=remainder(z[j]+size*noise(rng),g.L);
     double q=g.val(v,o,c,nullptr);
     if(log(generate_canonical<double,53>(rng))<2*(q-ell)){
       copy(v,v+2*n,z);ell=q;count++;
     }
   }
   rate[i]=double(count)/steps;
 }
}
