// The state summed over the shifts of its stripes: Psi(x) = sum_b psi(T_b x). One Fast per shift; electron k of copy b sits at T_b of electron k, so the rows give the relative signs.
#include <memory>
#include "fast.cpp"
static double WT[16]={1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1}; extern "C" void sweights(int n,const double*w){ for(int i=0;i<n;i++) WT[i]=w[i]; }
struct Sym { int nb,L,N; const int*map; std::vector<std::unique_ptr<Fast>> c; std::vector<double> A,An; double S,Sn,ref; // map: nb x L images of the sites
  void init(const Par*p,const double*coef,double c0,int nb_,const int*mp){ nb=nb_;map=mp;L=p->L;N=p->N; c.resize(nb); A.resize(nb);An.resize(nb); for(auto&q:c){ if(!q) q.reset(new Fast); q->cc=coef; q->init(p,coef,c0); } }
  bool start(const int8_t*x){ std::vector<int> at(N); place(x,L,at.data()); for(int b=0;b<nb;b++){ Fast&f=*c[b]; for(int i=0;i<L;i++) f.s[map[b*L+i]]=x[i]; for(int k=0;k<N;k++) f.at[k]=(at[k]/L)*L+map[b*L+at[k]%L]; if(!f.rebuild()) return false; } sum(); return true; }
  void sum(){ ref=-1e300; for(auto&f:c) ref=std::max(ref,f->lpsi0); S=0; for(int b=0;b<nb;b++){ Fast&f=*c[b]; A[b]=WT[b]*f.sg0*exp(f.lpsi0-ref)*(f.c0+f.cs); S+=A[b]; } }
  double ratio(int i,int j,int xi,int xj){ Sn=0; for(int b=0;b<nb;b++){ Fast&f=*c[b]; double x=f.propose(map[b*L+i],map[b*L+j],xi,xj,false); An[b]=x==0?0:WT[b]*f.sg0*exp(f.lpsi0-ref)*x*f.factor(); if(x==0) f.csn=f.cs; Sn+=An[b]; } return Sn/S; }
  bool accept(){ bool ok=true; for(int b=0;b<nb;b++) ok&=An[b]!=0||c[b]->ratio!=0; if(!ok) return false; for(auto&f:c) f->accept(); sum(); return true; }
  double eloc(){ for(auto&f:c) f->flush(); Fast&f=*c[0]; double E=0; const Par*m=f.m; int8_t*s=c0s(); for(int i=0;i<L;i++) E+=m->U*(s[i]==3); for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<4;d++){ int j=m->nn[4*i+d]; if(s[j]>>t&1) continue; E-=ratio(i,j,s[i]^(1<<t),s[j]^(1<<t)); } return E; }
  int8_t*c0s(){ return c[0]->s.data(); } };      // map of b = 0 is the identity
extern "C" void srun(const Par*mp,const double*coef,double c0,int nb,const int*map,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*ow,double*info){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1); tables();
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local Sym y; y.init(mp,coef,c0,nb,map); y.start(conf+(size_t)q*L); int8_t*s=y.c0s(); Rng r; memcpy(r.s,rng+4*q,32); int since=0;
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; int i,j,xi,xj; if(r.u()<pex){ i=r.k(L);j=mp->nn[4*i+r.k(4)]; if(!((s[i]==1&&s[j]==2)||(s[i]==2&&s[j]==1))) continue; xi=s[j];xj=s[i]; } else { int k=r.k(y.N),a=y.c[0]->at[k],t=a/L; i=a%L; j=mp->nn[4*i+r.k(4)]; if(s[j]>>t&1) continue; xi=s[i]^(1<<t); xj=s[j]^(1<<t); }
        double f=y.ratio(i,j,xi,xj); if(!(r.u()<f*f)) continue; if(!y.accept()) continue; acc++; if(++since>=every){ since=0; double l=log(fabs(y.S))+y.ref; for(auto&c:y.c) c->rebuild(); y.sum(); drift=std::max(drift,fabs(l-log(fabs(y.S))-y.ref)); } } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); const size_t o=(size_t)t*nc+q; if(oc) memcpy(oc+o*L,s,L); if(ol) ol[o]=log(fabs(y.S))+y.ref; if(ow) for(int b=0;b<nb;b++) ow[o*nb+b]=y.A[b]/y.S; if(oe) oe[o]=y.eloc(); } memcpy(conf+(size_t)q*L,s,L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
