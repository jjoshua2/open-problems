// neighbours of each configuration: ratio psi0(x')/psi0(x) and a(x') = c0 + c.f(x'), to try psi = psi0 G(a) offline
#include "fast.cpp"
extern "C" void fnbr(const Par*mp,const double*coef,double c0,int n,const int8_t*conf,int mx,int*cnt,double*a0,double*U,double*rat,double*an){ const int L=mp->L; scipy_openblas_set_num_threads64_(1); tables();
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); double u=0; for(int i=0;i<L;i++) u+=mp->U*(c.s[i]==3); U[q]=u; a0[q]=c0+c.cs; int k=0; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<4;d++){ int j=mp->nn[4*i+d]; if(c.s[j]>>t&1) continue; double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); if(x==0||k>=mx) continue; rat[(size_t)q*mx+k]=x; an[(size_t)q*mx+k]=c.factor(); k++; } cnt[q]=k; } }
