// Derivatives of log|psi0 (c0 + c.f)| with respect to the numbers of the propagator state (classes of pbf.py) and the raw features f.
#include "pbf.cpp"
namespace lc {
#include "loc.cpp"
template<int n> struct Du { double v; double d[n]; };
#define OPS(n) 
template<int n> static inline Du<n> operator+(Du<n> a,const Du<n>&b){ a.v+=b.v; for(int i=0;i<n;i++) a.d[i]+=b.d[i]; return a; }
template<int n> static inline Du<n> operator-(Du<n> a,const Du<n>&b){ a.v-=b.v; for(int i=0;i<n;i++) a.d[i]-=b.d[i]; return a; }
template<int n> static inline Du<n> operator*(const Du<n>&a,const Du<n>&b){ Du<n> c; c.v=a.v*b.v; for(int i=0;i<n;i++) c.d[i]=a.v*b.d[i]+a.d[i]*b.v; return c; }
template<int n> static inline Du<n> operator*(double a,Du<n> b){ b.v*=a; for(int i=0;i<n;i++) b.d[i]*=a; return b; }
template<class T> static T pairsum(const double*c,const T*g0,const T*h,const T*A,const T*B,double ei,double ej,bool same){ const double ee=ei*ej; T ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=ei*(g0[2]+g0[1]),yi=ei*(g0[2]-g0[1]),nj=h[0]+h[3],zj=h[0]-h[3],xj=ej*(h[2]+h[1]),yj=ej*(h[2]-h[1]);
  T z=c[0]*(ni*nj-(A[0]*B[0]+A[1]*B[2]+A[2]*B[1]+A[3]*B[3]))+c[1]*(zi*zj-(A[0]*B[0]-A[1]*B[2]-A[2]*B[1]+A[3]*B[3]))+c[2]*(xi*xj-ee*(A[3]*B[0]+A[2]*B[2]+A[1]*B[1]+A[0]*B[3]))+(-c[3])*(yi*yj+ee*(A[3]*B[0]-A[2]*B[2]-A[1]*B[1]+A[0]*B[3]))+c[4]*(ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]))+c[5]*(ni*zj-(A[0]*B[0]-A[1]*B[2]+A[2]*B[1]-A[3]*B[3]))+c[6]*ni+c[7]*xi+c[8]*zi;
  if(!same) z=z+c[9]*B[0]+c[10]*(B[0]*g0[3]-g0[2]*B[1])+c[11]*(B[0]*h[3]-B[2]*h[1])+c[12]*B[3]+c[13]*(B[3]*g0[0]-g0[1]*B[2])+c[14]*(B[3]*h[0]-B[1]*h[2])+c[15]*(B[0]*B[3]-B[2]*B[1]); return z; }
// adjoint: Tt, To (N x 2L), Yo (2L x 2L) such that d log|psi| = <Tt, dR> for the tables and sum O_ab [ (R^T To)_ab + Yo_ab ] for Phi -> (1 + O) Phi
struct Adj { std::vector<double> T,Rg,bT,L_,X1,P,Z,Tt,To,Yo,G; };
static double adjoint(const Par&m,const double*coef,double c0,const int8_t*s,const int*at,W1&w,double*feat,Adj&q,double&lp){ const int L=m.L,N=m.N,M=2*L,KB=m.KB; double cs; int sg; lp=eval(m,s,at,w,sg,feat,coef,&cs); const double a=c0+cs; lp+=log(fabs(a)); 
  for(auto*v:{&q.T,&q.Rg,&q.bT,&q.X1,&q.Tt,&q.To}) v->assign(N*M,0); q.L_.assign(M*M,0); q.Yo.resize(M*M); q.P.resize(N*N); q.Z.resize(M*N);
  gemm(0,0,M,N,N,m.Phi,N,w.Mi.data(),N,q.T.data(),N); gemm(0,0,M,N,N,m.bPhi,N,w.Mi.data(),N,q.bT.data(),N); for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const double*g=m.g+(size_t)w.rs[k*KB+d]*L; const double x=w.R[2*(k*KB+d)],y=w.R[2*(k*KB+d)+1]; double*o=&q.Rg[(size_t)k*M]; for(int j=0;j<L;j++){ o[j]+=x*g[j]; o[L+j]+=y*g[j]; } }
  const int ns=m.ns; std::vector<double>&Bl=q.G; Bl.resize((size_t)4*L*ns); auto gg=[&](int c,int b){ double v=0; for(int k=0;k<N;k++) v+=q.bT[(size_t)c*N+k]*q.Rg[(size_t)k*M+b]; return v; }; for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=m.nbS[i*ns+d]; for(int e=0;e<4;e++) Bl[4*(i*ns+d)+e]=gg((e>>1)*L+j,(e&1)*L+i); }
  static const int O[9]={0,7,14,21,28,38,44,54,64}; double cs2=0; for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ const int j=m.nbS[i*ns+d],h=m.shS[d],si=s[i],sj=s[j]; const double*C=coef+(size_t)(m.ycl[i]*m.nsh+h)*NTOT; double c[16]={0}; for(int e=0;e<9;e++) c[e]=C[O[e]+(e<4?EV[si][sj]:(e==5||e==8)?OD[si][sj]:AS[si][sj])]; c[5]*=OS[si][sj]; c[8]*=OS[si][sj]; if(h){ for(int p=0;p<2;p++){ int t=p?FL[si]*4+FL[sj]:si*4+sj; c[9+3*p]=C[70+t]; c[10+3*p]=C[86+t]; c[11+3*p]=C[102+t]; } c[15]=C[118+AS[si][sj]]; }
      typedef Du<16> T; T v[16]; const size_t ix[4]={(size_t)i*ns,(size_t)j*ns,(size_t)j*ns+m.shS[ns+d],(size_t)i*ns+d}; for(int b=0;b<4;b++) for(int e=0;e<4;e++){ T&x=v[4*b+e]; memset(x.d,0,sizeof x.d); x.v=Bl[4*ix[b]+e]; x.d[4*b+e]=1; } T z=pairsum<T>(c,v,v+4,v+8,v+12,m.eta[i],m.eta[j],i==j); cs2+=z.v;
      const int cc[4]={i,j,i,j},aa[4]={i,j,j,i}; for(int b=0;b<4;b++) for(int e=0;e<4;e++) q.L_[(size_t)((e>>1)*L+cc[b])*M+(e&1)*L+aa[b]]+=z.d[4*b+e]; }
  if(fabs(cs2-cs)>1e-6*(1+fabs(cs))) { fprintf(stderr,"adjoint: sums differ %g %g\n",cs,cs2); }
  gemm(0,1,M,N,M,q.L_.data(),M,q.Rg.data(),M,q.X1.data(),N);                      // Lam Rg^T
  gemm(1,0,N,N,M,q.bT.data(),N,q.X1.data(),N,q.P.data(),N); std::vector<double>&t=q.To; gemm(0,1,N,M,N,q.P.data(),N,q.T.data(),N,t.data(),M);     // (bT^T Lam Rg^T) T^T
  for(int k=0;k<N;k++) for(int b=0;b<M;b++) t[(size_t)k*M+b]=q.T[(size_t)b*N+k]-t[(size_t)k*M+b]/a;
  std::vector<double>&u=q.Tt; gemm(1,0,N,M,M,q.bT.data(),N,q.L_.data(),M,u.data(),M); std::vector<double> g2((size_t)N*M); for(int sp=0;sp<2;sp++){ scipy_cblas_dgemm64_(101,111,111,N,L,L,1.0,u.data()+sp*L,M,m.g,L,0.0,g2.data()+sp*L,M); } for(size_t e=0;e<g2.size();e++) u[e]=t[e]+g2[e]/a;     // g is symmetric
  // b is symmetric: Yo = b Lam Rg^T T^T / a, with b recovered from the caller
  return a; }
}
extern "C" int jgrad(const Pars*p,const lc::Par*lm,const double*b,const double*coef,double c0,int n,const int8_t*conf,double*ol,double*oa,int nP,const int*cB,const int*cH0,const int*cH,const int*cO,const float*sO,const int*cT0,const int*cT,const int*cE0,const int*cE,const float*sE,const int*cJ,const double*scale,float*O,float*Fe){
  Model m; *(Pars*)&m=*p; m.prep(); scipy_openblas_set_num_threads64_(1); lc::tables(); const int L=m.L,K=m.K,KB=m.KB,N=lm->N,M=2*L,P=lc::rk(lm); int bad=0;
#pragma omp parallel reduction(+:bad)
  { Chain<double> c; c.init(&m); lc::W1 w; w.init(L,N,KB); lc::Adj q; std::vector<double> G((size_t)M*M),G2((size_t)M*M),g(nP+1),f(P),bX((size_t)M*N);
#pragma omp for schedule(dynamic,1)
    for(int z=0;z<n;z++){ const int8_t*s=conf+(size_t)z*L; memcpy(c.s.data(),s,L); if(!c.refresh()){ bad++; continue; } auto&h=c.z[0]; oa[z]=lc::adjoint(*lm,coef,c0,s,h.at.data(),w,f.data(),q,ol[z]); for(int k=0;k<P;k++) Fe[(size_t)z*P+k]=(float)f[k];
      for(int sp=0;sp<2;sp++) gemm(0,0,L,N,L,1.0/oa[z],b,L,q.X1.data()+(size_t)sp*L*N,N,0.0,bX.data()+(size_t)sp*L*N,N); gemm(0,1,M,M,N,1.0,bX.data(),N,q.T.data(),N,0.0,q.Yo.data(),M);
      std::fill(g.begin(),g.end(),0.0); std::fill(G.begin(),G.end(),0.0); std::fill(G2.begin(),G2.end(),0.0); double*o=g.data()+1;
      for(int k=0;k<N;k++){ int t=h.at[k]/L,i=h.at[k]%L; const double*Tk=&q.Tt[(size_t)k*M],*Tq=&q.To[(size_t)k*M]; for(int d=0;d<KB;d++){ int a=m.nbB[i*KB+d]; o[cB[((t*L+i)*KB+d)*8+4*(s[i]==3)+s[a]]]+=c.D[t*L+a]*(Tk[t*L+a]+c.XX[t*L+a]*Tk[(1-t)*L+a]); double x=m.bv(t,i,d,s[i]==3,s[a]); double*y=&G[(size_t)(t*L+a)*M],*y2=&G2[(size_t)(t*L+a)*M];
#pragma omp simd
          for(int e=0;e<M;e++){ y[e]+=x*Tk[e]; y2[e]+=x*Tq[e]; } } }
      for(int t=0;t<2;t++) for(int a=0;a<L;a++){ int e=t*L+a; double Da=c.D[e],x=Da*G[(size_t)e*M+e],z2=Da*G[(size_t)e*M+(1-t)*L+a]; x+=c.XX[e]*z2; z2*=sE[e]; const int si=s[a]; const int*he=cE+(size_t)e*K*16+4*si,*hh=cH+(size_t)e*K*16+4*si; o[cE0[e*4+si]]+=z2; o[cH0[e*4+si]]+=x; for(int d=0;d<K;d++){ int u=16*d+s[m.nb[a*K+d]]; o[he[u]]+=z2; o[hh[u]]+=x; }
        const int*co=cO+(size_t)e*M; const float*so=sO+(size_t)e*M; const double*y=&G2[(size_t)e*M],*y2=&G2[(size_t)((1-t)*L+a)*M],*Y=&q.Yo[(size_t)e*M]; double E2=c.D[(1-t)*L+a]*c.XX[(1-t)*L+a]; for(int u=0;u<M;u++) o[co[u]]+=so[u]*(Da*y[u]+E2*y2[u]+Y[u]); }
      for(int a=0;a<L;a++){ o[cT0[4*a+s[a]]]+=1; const int*h2=cT+(size_t)a*K*16+4*s[a]; for(int d=0;d<K;d++) o[h2[16*d+s[m.nb[a*K+d]]]]+=1; double x[3]={(double)Q(s[a]),(double)Sz(s[a]),(double)Pd(s[a])}; for(int f_=0;f_<3;f_++) if(x[f_]!=0){ const int*cj=cJ+((size_t)f_*L+a)*L; for(int u=0;u<L;u++) o[cj[u]]+=0.5*x[f_]*(f_==0?Q(s[u]):f_==1?Sz(s[u]):Pd(s[u])); } }
      for(int k=0;k<nP;k++) O[(size_t)z*nP+k]=(float)(o[k]*scale[k]); } }
  return bad; }
