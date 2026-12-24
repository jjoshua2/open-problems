#include <time.h>
#include <chrono>
#ifdef F2
#include "fast2.cpp"
#else
#include "fast.cpp"
#endif
extern "C" void bench(const Par*mp,const double*coef,double c0,const int8_t*conf,double*o){ const int L=mp->L; scipy_openblas_set_num_threads64_(1); Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf,conf+L,c.s.begin()); c.refresh(); auto now=[]{ timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t); return t.tv_sec+1e-9*t.tv_nsec; }; double tp=0,tf=0; int n=0; double sr=0; double E=0,A=0; for(int rep=0;rep<6;rep++) for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<4;d++){ int j=mp->nn[4*i+d]; if(c.s[j]>>t&1) continue; double a=now(); double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); double b=now(); double f=c.factor(); double e=now(); tp+=b-a; tf+=e-b; n++; sr+=c.r; E+=x*f; A+=fabs(x); } o[0]=n;o[1]=tp/n*1e6;o[2]=tf/n*1e6;o[3]=sr/n;o[4]=E;o[5]=A; double a=now(); for(int q=0;q<5;q++) c.rebuild(); o[6]=(now()-a)/5*1e6; }
