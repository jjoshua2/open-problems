// Independent samplers for the rs 10 square cells. Coordinates are in rs units.
// Reuses the value-only path (wave/fast.cpp) and the gradient path (return/native.cpp)
// of research/heg-periodic-fields. Both are compared with a third, NumPy evaluator in check.py.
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
#undef H
#undef M
namespace value{
#include "wave/fast.cpp"
}
using grad::sq;
struct Cell{
  int n,u,h,order;double L,K;const double*c;
  value::Value<2> v;grad::Gas<2> g;
  // K is the kinetic prefactor in microhartree per electron.
  Cell(int n,int u,double r,double*p,int o,double*c,double*trial):n(n),u(u),h(2*n),order(o),K(5e5/n/r/r),c(c),v(n,u,r,p),g(n,u,r,p){L=v.L;g.trial=trial;}
  double log(const double*x)const{return v.val(x,order,c,nullptr);}
  double grads(const double*x,double*q){return g.eval(x,q);}
};
static double norm2(const double*q,int h){double s=0;for(int j=0;j<h;j++)s+=q[j]*q[j];return s;}
// mode 0: |psi|^2 with symmetric moves. Each move is one electron (probability 1-pall)
//         or all electrons (probability pall). Random scan, so every block is reversible.
// mode 1: |psi|^2 (c+K|grad log psi|^2): blocks of mode-0 moves, accepted on the guide ratio.
// mode 2: the original gradient-guided kernel, copied from Gas::chain after its warmup.
// x (chains,h) is start and end state. out (chains,count,h). stat (chains,4) holds acceptances.
extern "C" void gapwalk(int n,int u,double r,double*p,int o,double*c,double*trial,int mode,int seed,int chains,
    int burn,int count,int moves,double s1,double sall,double pall,double guide,int small,int mala,double smala,double*x,double*out,double*stat){
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<chains;i++){
    Cell cell(n,u,r,p,o,c,trial);const int h=cell.h;const double L=cell.L;
    std::seed_seq seq{seed,i};std::mt19937_64 rng(seq);
    std::normal_distribution<> noise;std::uniform_real_distribution<> uni;
    std::vector<double> z(x+i*h,x+(i+1)*h),y(z),b(z),g(grad::H),q(grad::H),dx(h);
    double l=cell.log(z.data());double na[4]={},nt[4]={1e-300,1e-300,1e-300,1e-300};
    double T=0;if(mode==1){cell.grads(z.data(),g.data());T=cell.K*norm2(g.data(),h);}
    if(mode==2)cell.grads(z.data(),g.data());
    for(int t=-burn;t<count;t++){
      double l0=l;if(mode==1)b=z;
      if(mode<2)for(int m=0;m<moves;m++){
        y=z;bool all=uni(rng)<pall;
        if(all)for(int j=0;j<h;j++)y[j]=remainder(z[j]+sall*noise(rng),L);
        else{int e=std::min(n-1,int(uni(rng)*n));for(int d=0;d<2;d++)y[2*e+d]=remainder(z[2*e+d]+s1*noise(rng),L);}
        double v=cell.log(y.data());nt[all]++;
        if(std::log(uni(rng))<2*(v-l)){z.swap(y);l=v;na[all]++;}
      }
      if(mode==1){
        cell.grads(z.data(),q.data());double Q=cell.K*norm2(q.data(),h);nt[2]++;
        if(uni(rng)<(guide+Q)/(guide+T)){T=Q;g.swap(q);na[2]++;}else{z=b;l=l0;}
        // Small all-electron moves over a wide range of scales. Close to a node the guide
        // weight is large, and only moves of the size of the distance to the node can leave.
        for(int m=0;m<small;m++){
          double s=.12*std::pow(10.,-2.5*uni(rng));
          for(int j=0;j<h;j++)y[j]=remainder(z[j]+s*noise(rng),L);
          double v=cell.grads(y.data(),q.data()),Q=cell.K*norm2(q.data(),h);nt[3]++;
          if(std::log(uni(rng))<2*(v-l)+std::log((guide+Q)/(guide+T))){z.swap(y);g.swap(q);l=v;T=Q;na[3]++;}
        }
        // Gradient-guided moves decorrelate the bulk fastest. Same proposal as mode 2, guided target.
        for(int m=0;m<mala;m++){
          for(int j=0;j<h;j++){dx[j]=smala*(noise(rng)+smala*std::clamp(g[j],-2./smala,2./smala));y[j]=remainder(z[j]+dx[j],L);}
          double v=cell.grads(y.data(),q.data()),Q=cell.K*norm2(q.data(),h),a=2*(v-l)+std::log((guide+Q)/(guide+T));
          for(int j=0;j<h;j++)a+=.5*(sq(dx[j]/smala-smala*std::clamp(g[j],-2./smala,2./smala))-sq(dx[j]/smala+smala*std::clamp(q[j],-2./smala,2./smala)));
          if(std::log(uni(rng))<a){z.swap(y);g.swap(q);l=v;T=Q;}
        }
      }
      if(mode==2)for(int m=0;m<moves;m++){
        bool rw=uni(rng)<.03;double s=s1*(rw?.42:1.),drift=rw?0:s;
        for(int j=0;j<h;j++){dx[j]=s*(noise(rng)+drift*std::clamp(g[j],-2./s,2./s));y[j]=remainder(z[j]+dx[j],L);}
        double v=cell.grads(y.data(),q.data()),a=2*(v-l);
        for(int j=0;j<h;j++)a+=.5*(sq(dx[j]/s-drift*std::clamp(g[j],-2./s,2./s))-sq(dx[j]/s+drift*std::clamp(q[j],-2./s,2./s)));
        nt[rw?1:0]++;
        if(std::log(uni(rng))<a){z.swap(y);g.swap(q);l=v;na[rw?1:0]++;}
      }
      if(t>=0)std::copy(z.begin(),z.end(),out+(size_t(i)*count+t)*h);
    }
    std::copy(z.begin(),z.end(),x+i*h);
    for(int j=0;j<4;j++)stat[4*i+j]=na[j]/nt[j];
  }
}
extern "C" void gaplogs(int n,int u,double r,double*p,int o,double*c,double*trial,int m,double*x,double*out){
  #pragma omp parallel
  {Cell cell(n,u,r,p,o,c,trial);
  #pragma omp for
  for(int i=0;i<m;i++)out[i]=cell.log(x+size_t(i)*cell.h);}
}
