// Site or plane-wave Slater determinants and short-range pair correlations.
// Positions are Cartesian x/rs. For 2D, translation by the first lattice vector changes sign.
#include "periodic.h"
constexpr int M=32,N=64,H=192;
const double radius[]={.85,1.20,1.60,2.15,2.65,3.04,4.1,5.5,7.58};
template<int D>struct Model:Box<D>{
 using Box<D>::n;using Box<D>::L;
 int k,h,m;double r,*p,*site;
 Model(int size,double R,double*P,double*X):Box<D>(size),k(D==3?6:9),h(D*size),m(size/2),r(R),p(P),site(X){}
 // Smooth compact support. Exactly one image in support, with all derivatives through order two zero at cutoff.
 double det(const double*x,int spin,double*g,double&lap,double&sign,double a){
    double A[M][M],I[M][M]={},d[M][M][D],q[M][M];
    for(int i=0;i<m;i++){
       I[i][i]=1;int l=i+spin*m;
       if(a<=0){
         for(int j=0;j<m;j+=2){
           auto w=site+(j/2)*D;double arg=0,k2=0;
           for(int b=0;b<D;b++){arg+=w[b]*x[l*D+b];k2+=w[b]*w[b];}
           double c=cos(arg),s=sin(arg);
           A[i][j]=c;A[i][j+1]=s;q[i][j]=-c*k2;q[i][j+1]=-s*k2;
           for(int b=0;b<D;b++){d[i][j][b]=-s*w[b];d[i][j+1][b]=c*w[b];}
         }
       }else for(int j=0;j<m;j++){
          double v[D];auto pos=site+(j+spin*m)*D;
          double t=this->delta(x+l*D,pos,v);double y=4*t/(L*L);
          if(y>=1){A[i][j]=q[i][j]=0.;fill_n(d[i][j],D,0.);continue;}
          double f=exp(-.5*a*t);
          if(D==2){
             double s=x[l*D]-pos[0]-v[0]-(x[l*D+1]-pos[1]-v[1])/root3;
             if(lround(s/L)%2!=0)f=-f;
          }
          double w=1,b=0,c=0;
          if(y>.64){
             double z=(1-y)/.36,jac=-4/(.36*L*L);
             w=z*z*z*(10+z*(-15+6*z));b=30*sq(z*(1-z))*jac;c=60*z*(1-z)*(1-2*z)*jac*jac;
          }
          A[i][j]=f*w;
          for(int j1=0;j1<D;j1++)d[i][j][j1]=f*(2*b-a*w)*v[j1];
          q[i][j]=f*((a*a*t-a*D)*w+(2*D-4*a*t)*b+4*t*c);
       }
    }
    double logabs=0;
    for(int i=0;i<m;i++){
       int u=i;
       for(int j=i+1;j<m;j++)if(abs(A[j][i])>abs(A[u][i]))u=j;
       if(i!=u){swap(A[u],A[i]);swap(I[u],I[i]);sign=-sign;}
       double z=A[i][i];if(abs(z)<1e-100){sign=0;return -INFINITY;}
       if(z<0)sign=-sign;
       logabs+=log(abs(z));double inv=1/z;
       for(int j=0;j<m;j++){I[i][j]*=inv;A[i][j]*=inv;}
       for(int l=0;l<m;l++)if(l!=i){
          double b=A[l][i];if(!b)continue;
          for(int j=0;j<m;j++){A[l][j]-=b*A[i][j];I[l][j]-=b*I[i][j];}
       }
    }
    for(int i=0;i<m;i++){
       auto u=g+(i+spin*m)*D;
       for(int j=0;j<m;j++){
          for(int b=0;b<D;b++)u[b]+=I[j][i]*d[i][j][b];
          lap+=I[j][i]*q[i][j];
       }
       for(int b=0;b<D;b++)lap-=sq(u[b]);
    }
    return logabs;
 }
 // Parameter order: localization precision, k charge and k spin radial weights.
 double eval(const double*x,double*g,double&lap,double&sign,double*feat=nullptr){
    fill_n(g,h,0.);lap=0.;sign=1.;
    double z=det(x,0,g,lap,sign,p[0]);z+=det(x,1,g,lap,sign,p[0]);
    if(!sign)return -INFINITY;
    if(feat)fill_n(feat,(h+1)*(2*k+1),0.);
    if(feat&&p[0]>0){
       double tmp[H]={},l=0,sgn=1,dh=.0001;
       for(int t:{1,-1}){
          fill_n(tmp,h,0.);double val=det(x,0,tmp,l,sgn,p[0]+t*dh);val+=det(x,1,tmp,l,sgn,p[0]+t*dh);
          feat[0]+=t*val/(2*dh);
          for(int j=0;j<h;j++)feat[1+j]+=t*tmp[j]/(2*dh);
       }
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double v[D],t=this->delta(x+D*i,x+D*j,v);
       if(t>=sq(radius[k-1]))continue;
       double dist=sqrt(t),s=(i<m)==(j<m)?1.:-1.,grad=0,curv=0;
       if(dist<1.3){
           double c=r/(D+s),b=1-dist/1.3,f=sq(b*b);
           z-=c*1.3/6*f*b*b;grad+=c*f*b/dist;curv-=5*c/1.3*f;
       }
       for(int l=k-1;l>=0&&dist<radius[l];l--){
           double y=dist/radius[l],b=1-y,t=b*b*b,w=t*b*(1+4*y);
           double u=-20*t/sq(radius[l]),q=-20*b*b*(1-4*y)/sq(radius[l]);
           double a=p[1+l]+s*p[1+l+k];z+=a*w;grad+=a*u;curv+=a*q;
           if(feat)for(int c=0;c<2;c++){
              double*o=feat+(1+l+c*k)*(1+h);double a=c?s:1;
              o[0]+=a*w;
              for(int b=0;b<D;b++){o[1+i*D+b]+=a*u*v[b];o[1+j*D+b]-=a*u*v[b];}
           }
       }
       for(int b=0;b<D;b++){g[i*D+b]+=grad*v[b];g[j*D+b]-=grad*v[b];}
       lap+=2*(curv+(D-1)*grad);
    }
    return z;
 }
 void chain(int seed,int burn,int count,int thin,double step,double*x,double*out){
    mt19937_64 rng(seed);normal_distribution<> noise;uniform_real_distribution<> uni;
    double g[H],q[H],y[H],dx[H],lap,sign;double l=eval(x,g,lap,sign);
    int acc=0;
    for(int it=-burn;it<count*thin;it++){
       int mode=uni(rng)<.08?1:0;int pick=int(n*uni(rng));
       double b=step*(mode?1.85:1.),drift=mode?0:b;
       for(int j=0;j<h;j++){
          dx[j]=mode&&j/D!=pick?0:b*(noise(rng)+drift*clamp(g[j],-2/b,2/b));y[j]=x[j]+dx[j];
       }
       double la,sg,lv=eval(y,q,la,sg),rat=2*(lv-l);
       if(drift&&sg)for(int j=0;j<h;j++)rat+=.5*(sq(dx[j]/b-drift*clamp(g[j],-2/b,2/b))-sq(dx[j]/b+drift*clamp(q[j],-2/b,2/b)));
       if(sg&&log(uni(rng))<rat){
          l=lv;lap=la;sign=sg;copy_n(y,h,x);copy_n(q,h,g);acc+=it>=0;
       }
       if(it>=0&&(it+1)%thin==0){
          double g2=0;for(int j=0;j<h;j++)g2+=sq(g[j]);
          double K=5e5/(n*r*r),V=1e6*this->energy(x)/(n*r);
          out[0]=l;out[1]=sign;out[2]=-K*(lap+g2);out[3]=K*g2;out[4]=V;
          out[5]=V+out[2];out[6]=double(acc)/(it+1);copy_n(x,h,out+7);out+=7+h;
       }
    }
 }
};
template<int D>void many(int n,double r,double*p,double*site,int seed,int rows,int burn,int count,int thin,double step,double*X,double*Y,double*F){
 Model<D> m(n,r,p,site);int h=n*D;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<rows;i++){
    if(seed>0)m.chain(seed+i,burn,count,thin,step,X+h*i,Y+count*(h+7)*i);
    else{
       double*y=Y+i*(3+h);
       y[0]=m.eval(X+i*h,y+3,y[1],y[2],F?F+(2*m.k+1)*(h+1)*i:nullptr);
    }
 }
}
extern "C" void fermion(int d,int n,double r,double*p,double*site,int seed,int rows,int burn,int count,int thin,double step,double*X,double*Y,double*F){
 (d==3?many<3>:many<2>)(n,r,p,site,seed,rows,burn,count,thin,step,X,Y,F);
}
