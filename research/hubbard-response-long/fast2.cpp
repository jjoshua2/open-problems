// Fast ratios for the response state of loc.cpp: psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)), f from the local entries of G = b Phi (R Phi)^-1 R g.
// A move changes R by U K-like terms of rank r (changed columns A: the sites whose field, gate or state changes, both spins; changed rows: moved electrons and
// electrons whose own site changes class):  R' = R + U P,  S = 1 + P Phi W^-1 U,  det W' = det W det S,
//      G' = G + (b Phi W^-1 U) S^-1 P (g - Phi W^-1 R g).           So no step grows with the number of electrons except the update after an accepted move.
#include <cstdio>
#include <cstdlib>
#include "loc.cpp"
#ifndef FTYPE
#define FTYPE float
#endif
typedef FTYPE FT;
#include <sys/mman.h>
#include <new>
// big arrays on huge pages: rows are picked all over them
template<class T> struct Huge { typedef T value_type; Huge(){} template<class U> Huge(const Huge<U>&){} T*allocate(size_t n){ const size_t H=(size_t)1<<21,b=(n*sizeof(T)+H-1)/H*H; void*p=nullptr; if(posix_memalign(&p,H,b)) throw std::bad_alloc(); madvise(p,b,MADV_HUGEPAGE); return (T*)p; } void deallocate(T*p,size_t){ free(p); } template<class U> bool operator==(const Huge<U>&)const{return true;} template<class U> bool operator!=(const Huge<U>&)const{return false;} };
typedef std::vector<FT,Huge<FT>> Big;
static inline void rk_update(I m,I n,I k,double al,const float*A,I la,const float*B,I lb,float*C,I lc){ scipy_cblas_sgemm64_(101,112,111,m,n,k,(float)al,A,la,B,lb,1.0f,C,lc); }
static inline void rk_update(I m,I n,I k,double al,const double*A,I la,const double*B,I lb,double*C,I lc){ scipy_cblas_dgemm64_(101,112,111,m,n,k,al,A,la,B,lb,1.0,C,lc); }
static inline void mul(I m,I n,I k,const float*A,I la,const float*B,I lb,float*C,I lc){ scipy_cblas_sgemm64_(101,111,111,m,n,k,1.0f,A,la,B,lb,0.0f,C,lc); }
static inline void mul(I m,I n,I k,const double*A,I la,const double*B,I lb,double*C,I lc){ scipy_cblas_dgemm64_(101,111,111,m,n,k,1.0,A,la,B,lb,0.0,C,lc); }
static inline void axpy(int M,FT a,const FT*__restrict x,FT*__restrict y){
#pragma omp simd
  for(int z=0;z<M;z++) y[z]+=a*x[z]; }
static const int RX=32;                 // most changed columns + rows
struct Fast { const Par*m; int L,N,M,KB,K,ns; Big Tt,Bt,Q; std::vector<FT> Gl; std::vector<double> D0,X,fq,fs,fp; std::vector<int8_t> s; std::vector<int> at,idx; double c0,cs,lpsi0; int sg0; W1 w; const double*cc; std::vector<double> cft;  // Tt,Bt: N x 2L; Q = g - Phi W^-1 R g; Gl[L][ns][4] = G[(j,sc),(i,sa)]
  std::vector<std::vector<std::pair<int,int>>> rnb,rB; int since=0;
  std::vector<FT> Cs; Big AT,AB,RQ; std::vector<char> hasA; bool cached=false; struct Sh{ int off,lo,hi; std::vector<std::pair<int,int>> ex; }; std::vector<Sh> sh;   // partner site of slot d: i+off on lo..hi, the rest listed
  void perm(int d,const FT*__restrict a,FT*__restrict o) const { const Sh&q=sh[d]; const FT*b=a+q.off;
#pragma omp simd
    for(int i=q.lo;i<q.hi;i++) o[i]=b[i];
    for(auto&x:q.ex) o[x.first]=a[x.second]; }
  void setc(int i,int d,const int8_t*st){ const double*c=&cft[(size_t)((m->ycl[i]*m->nsh+m->shS[d])*16+st[i]*4+st[m->nbS[i*ns+d]])*16]; for(int e=0;e<16;e++) Cs[(size_t)(d*16+e)*L+i]=(FT)c[e]; }
  void patch(const int8_t*st){ for(int e=0;e<2;e++) for(int d=0;d<ns;d++){ setc(site[e],d,st); setc(m->nbS[site[e]*ns+d],m->shS[ns+d],st); } }
  // move
  int nch,site[2],os[2],ns_[2]; int na,As[RX],Ac[RX]; int nr,rk_[4],rnew[4]; int r; double ratio; std::vector<FT> E0,E1,F,Gn; double S[RX*RX],Si[RX*RX]; double nD[2][RX],nX[2][RX]; double csn; int csite[RX],ncs; std::vector<double> rho; std::vector<int> rhoi[4]; std::vector<double> rhov[4];
  void init(const Par*p,const double*coef,double c0_){ m=p;L=m->L;N=m->N;M=2*L;KB=m->KB;K=m->K;ns=m->ns;c0=c0_; tables(); w.init(L,N,KB); Tt.resize(N*M);Bt.resize(N*M);Q.resize(M*M);Gl.resize(4*L*ns);Gn=Gl; Cs.resize((size_t)16*ns*L); sh.resize(ns); for(int d=0;d<ns;d++){ std::vector<int> cnt(2*L+1,0); for(int i=0;i<L;i++) cnt[m->nbS[i*ns+d]-i+L]++; Sh&q=sh[d]; q.ex.clear(); q.off=(int)(std::max_element(cnt.begin(),cnt.end())-cnt.begin())-L; q.lo=std::max(0,-q.off); q.hi=std::min(L,L-q.off); for(int i=0;i<L;i++) if(m->nbS[i*ns+d]!=i+q.off) q.ex.push_back({i,m->nbS[i*ns+d]}); }D0.resize(M);X.resize(M);fq.resize(L);fs.resize(L);fp.resize(L);s.resize(L);at.resize(N);idx.resize(M); E0.resize(RX*M);E1.resize(RX*M);F.resize(RX*M);
    rnb.assign(L,{});rB.assign(L,{}); for(int i=0;i<L;i++){ for(int d=0;d<K;d++) rnb[m->nb[i*K+d]].push_back({i,d}); for(int d=0;d<KB;d++) rB[m->nbB[i*KB+d]].push_back({i,d}); }
    cft.assign((size_t)m->ncl*m->nsh*16*16,0); static const int O[9]={0,7,14,21,28,38,44,54,64}; for(int y=0;y<m->ncl;y++) for(int h=0;h<m->nsh;h++) for(int a=0;a<4;a++) for(int b=0;b<4;b++){ const double*c=coef+(size_t)(y*m->nsh+h)*NTOT; double*o=&cft[(size_t)((y*m->nsh+h)*16+a*4+b)*16]; for(int e=0;e<9;e++) o[e]=c[O[e]+(e<4?EV[a][b]:(e==5||e==8)?OD[a][b]:AS[a][b])]; o[5]*=OS[a][b]; o[8]*=OS[a][b]; if(h){ for(int q=0;q<2;q++){ int t=q?FL[a]*4+FL[b]:a*4+b; o[9+3*q]=c[70+t]; o[10+3*q]=c[86+t]; o[11+3*q]=c[102+t]; } o[15]=c[118+AS[a][b]]; } }
  }
  double contract(const FT*G) const { static thread_local std::vector<FT> bf; bf.resize((size_t)8*L); double z=0; const double*E=m->eta; const FT*u0=G,*u1=G+L,*u2=G+2*L,*u3=G+3*L; static thread_local std::vector<FT> ev,ew; ev.assign(E,E+L); ew.resize(L); const FT*ei=ev.data(); FT*ej=ew.data();
    for(int d=0;d<ns;d++){ const FT*B0=G+(size_t)(d*4)*L,*B1=B0+L,*B2=B1+L,*B3=B2+L; FT*h[4],*A[4]; const int bk=m->shS[ns+d]; for(int e=0;e<4;e++){ h[e]=&bf[(size_t)e*L]; A[e]=&bf[(size_t)(4+e)*L]; perm(d,G+(size_t)e*L,h[e]); perm(d,G+(size_t)(bk*4+e)*L,A[e]); } perm(d,ei,ej); const FT*c=&Cs[(size_t)d*16*L]; const FT*h0=h[0],*h1=h[1],*h2=h[2],*h3=h[3],*A0=A[0],*A1=A[1],*A2=A[2],*A3=A[3]; const int L_=L; FT y=0;
#pragma omp simd reduction(+:y)
      for(int i=0;i<L_;i++){ const FT g0=u0[i],g1=u1[i],g2=u2[i],g3=u3[i],ni=g0+g3,zi=g0-g3,xi=ei[i]*(g2+g1),yi=ei[i]*(g2-g1),nj=h0[i]+h3[i],zj=h0[i]-h3[i],xj=ej[i]*(h2[i]+h1[i]),yj=ej[i]*(h2[i]-h1[i]),ee=ei[i]*ej[i],p0=A0[i]*B0[i],p1=A1[i]*B2[i],p2=A2[i]*B1[i],p3=A3[i]*B3[i],q0=A3[i]*B0[i],q1=A2[i]*B2[i],q2=A1[i]*B1[i],q3=A0[i]*B3[i];
        y+=c[i]*(ni*nj-(p0+p1+p2+p3))+c[L_+i]*(zi*zj-(p0-p1-p2+p3))+c[2*L_+i]*(xi*xj-ee*(q0+q1+q2+q3))+c[3*L_+i]*(-yi*yj-ee*(q0-q1-q2+q3))+c[4*L_+i]*(ni*xj-ej[i]*(A1[i]*B0[i]+A0[i]*B2[i]+A3[i]*B1[i]+A2[i]*B3[i]))+c[5*L_+i]*(ni*zj-(p0-p1+p2-p3))+c[6*L_+i]*ni+c[7*L_+i]*xi+c[8*L_+i]*zi; }
      z+=y; if(!d) continue; y=0;
#pragma omp simd reduction(+:y)
      for(int i=0;i<L_;i++) y+=c[9*L_+i]*B0[i]+c[10*L_+i]*(B0[i]*u3[i]-u2[i]*B1[i])+c[11*L_+i]*(B0[i]*h3[i]-B2[i]*h1[i])+c[12*L_+i]*B3[i]+c[13*L_+i]*(B3[i]*u0[i]-u1[i]*B2[i])+c[14*L_+i]*(B3[i]*h0[i]-B1[i]*h2[i])+c[15*L_+i]*(B0[i]*B3[i]-B2[i]*B1[i]);
      z+=y; } return z; }
  static double q_(int x){return (x&1)+(x>>1)-1;} static double z_(int x){return (x&1)-(x>>1);} static double p_(int x){return x==0||x==3;}
  double fld(const double*h0,const double*h,int t,int i,const int8_t*st) const { double a=h0[(t*L+i)*4+st[i]]; for(int d=0;d<K;d++) a+=h[((size_t)(t*L+i)*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; return a; }
  bool refresh(){ place(s.data(),L,at.data()); return rebuild(); }
  bool rebuild(){ since=0; std::fill(idx.begin(),idx.end(),-1); for(int k=0;k<N;k++) idx[at[k]]=k; double x; lpsi0=eval(*m,s.data(),at.data(),w,sg0,nullptr,nullptr,&x,true); if(!(lpsi0>-1e299)) return false; for(int a=0;a<M;a++){ D0[a]=w.D0[a]; X[a]=w.X[a]; }   // at keeps its order, so the sign is that of the row order
    static thread_local std::vector<double> T,Rg,G; T.resize(M*N); Rg.assign(N*M,0); G.resize(M*M); gemm(0,0,M,N,N,m->Phi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Tt[k*M+a]=T[a*N+k]; 
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const double*gg=m->g+(size_t)w.rs[k*KB+d]*L; const double a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; double*o=&Rg[(size_t)k*M]; for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o[L+j]+=b*gg[j]; } }
    gemm(0,0,M,M,N,T.data(),N,Rg.data(),M,G.data(),M); for(int a=0;a<M;a++) for(int b=0;b<M;b++) Q[a*M+b]=(a/L==b/L?m->g[(size_t)(a%L)*L+b%L]:0)-G[a*M+b];
    gemm(0,0,M,N,N,m->bPhi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Bt[k*M+a]=T[a*N+k];
    for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; for(int c=0;c<2;c++) for(int a=0;a<2;a++){ double v=0; const double*t=&T[(size_t)(c*L+j)*N]; for(int k=0;k<N;k++) v+=t[k]*Rg[(size_t)k*M+a*L+i]; Gl[(size_t)(4*d+2*c+a)*L+i]=v; } }
    for(int i=0;i<L;i++){ double a=0,b=0,c=0; for(int j=0;j<L;j++){ a+=m->w[i*L+j]*q_(s[j]); b+=m->u[i*L+j]*z_(s[j]); c+=m->v[i*L+j]*p_(s[j]); } fq[i]=a;fs[i]=b;fp[i]=c; }
    for(int i=0;i<L;i++) for(int d=0;d<ns;d++) setc(i,d,s.data()); cached=false; cs=contract(Gl.data()); return true; }
  // sites a, b take the states na, nb: returns psi0(x') / psi0(x) (rows keep their order)
  double propose(int a,int b,int xa,int xb,bool swap){ if(cached&&((s[a]^xa)==3||(s[b]^xb)==3)) cached=false;   // the kept sums cover one-electron hops only
    site[0]=a;site[1]=b;os[0]=s[a];os[1]=s[b];ns_[0]=xa;ns_[1]=xb; int8_t*st=s.data(); ncs=0; csite[ncs++]=a; csite[ncs++]=b; for(int e=0;e<2;e++) for(auto&x:rnb[site[e]]){ bool seen=false; for(int c=0;c<ncs;c++) seen|=csite[c]==x.first; if(!seen) csite[ncs++]=x.first; }
    double dj=0; for(int e=0;e<2;e++){ int i=site[e]; dj-=m->t0[4*i+st[i]]; } auto tl=[&](){ double x=0; for(int c=0;c<ncs;c++){ int i=csite[c]; for(int d=0;d<K;d++) x+=m->t[((size_t)i*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; } return x; }; dj-=tl();
    st[a]=xa;st[b]=xb; for(int e=0;e<2;e++){ int i=site[e]; dj+=m->t0[4*i+st[i]]; } dj+=tl(); for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ nD[t][c]=exp(fld(m->h0,m->h,t,csite[c],st)); nX[t][c]=fld(m->e0,m->e,t,csite[c],st); } st[a]=os[0];st[b]=os[1];
    auto quad=[&](const double*W,const std::vector<double>&f,double da,double db){ return da*f[a]+db*f[b]+.5*(da*da*W[(size_t)a*L+a]+db*db*W[(size_t)b*L+b])+da*db*W[(size_t)a*L+b]; }; dj+=quad(m->w,fq,q_(xa)-q_(os[0]),q_(xb)-q_(os[1]))+quad(m->u,fs,z_(xa)-z_(os[0]),z_(xb)-z_(os[1]))+quad(m->v,fp,p_(xa)-p_(os[0]),p_(xb)-p_(os[1]));
    nr=0; for(int t=0;t<2;t++){ int oa=os[0]>>t&1,ob=os[1]>>t&1,za=xa>>t&1,zb=xb>>t&1; if(oa!=za){ int fr=oa?a:b,to=oa?b:a; rk_[nr]=idx[t*L+fr]; rnew[nr++]=t*L+to; } else { if(oa&&(os[0]==3)!=(xa==3)){ rk_[nr]=idx[t*L+a]; rnew[nr++]=t*L+a; } if(ob&&(os[1]==3)!=(xb==3)){ rk_[nr]=idx[t*L+b]; rnew[nr++]=t*L+b; } } }
    na=2*ncs; r=na+nr; if(r>RX||ncs>RX/2){ fprintf(stderr,"fast.cpp: field range too long\n"); abort(); } memset(E0.data(),0,sizeof(FT)*r*M); auto ns1=[&](int j){return j==a?xa:j==b?xb:(int)st[j];};
    tU.clear(); for(int c=0;c<ncs;c++){ ck[c].clear();cu[c].clear();cv[c].clear(); int j=csite[c]; Ac[c]=j; Ac[c+ncs]=L+j; int x0=st[j],x1=ns1(j); cx0[c]=x0; cx1[c]=x1; for(int t=0;t<2;t++){ double d0=D0[t*L+j],d1=nD[t][c],y0=d0*X[t*L+j],y1=d1*nX[t][c]; cd[c][t][0]=d1; cd[c][t][1]=-d0; cd[c][t][2]=y1; cd[c][t][3]=-y0; auto one=[&](int i,int d,int k,double sg){ const double*bb=m->B+((size_t)(t*L+i)*KB+d)*8+4*(st[i]==3); double b0=bb[x0],b1=bb[x1],same=sg*(b1*d1-b0*d0),mix=sg*(b1*y1-b0*y0); if(t) pushc(c,k,mix,same); else pushc(c,k,same,mix); };
        if(cached){ for(int q=0;q<nr;q++){ int o=at[rk_[q]]; if(o/L!=t) continue; for(int d=0;d<KB;d++) if(m->nbB[(o%L)*KB+d]==j) one(o%L,d,rk_[q],-1); } }
        else for(auto&x:rB[j]){ int i=x.first,k=idx[t*L+i]; if(k<0) continue; bool ch=false; for(int q=0;q<nr;q++) ch|=rk_[q]==k; if(!ch) one(i,x.second,k,1); } } if(cached) columns(c,Tt.data(),AT.data(),E0.data()); else for(size_t z=0;z<ck[c].size();z++){ tU.push_back({ck[c][z],c,(FT)cu[c][z]}); tU.push_back({ck[c][z],c+ncs,(FT)cv[c][z]}); } }
    if(!cached){ bysource(tU,N); gather(tU,Tt.data(),E0.data()); }
    for(int q=0;q<nr;q++) memcpy(&E0[(size_t)(na+q)*M],&Tt[(size_t)rk_[q]*M],sizeof(FT)*M);
    for(int q=0;q<nr;q++){ rhoi[q].clear();rhov[q].clear(); int t=rnew[q]/L,i=rnew[q]%L,cl=(i==a?xa:i==b?xb:st[i])==3; rcl[q]=cl; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d],c=-1; for(int e=0;e<ncs;e++) if(csite[e]==j) c=e; double dd=c<0?D0[t*L+j]:nD[t][c],xx=c<0?X[t*L+j]:nX[t][c],v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+ns1(j)]*dd; rhoi[q].push_back(t*L+j);rhov[q].push_back(v); rhoi[q].push_back((1-t)*L+j);rhov[q].push_back(v*xx); }
    }
    for(int c=0;c<r;c++){ const FT*e=&E0[(size_t)c*M]; for(int q=0;q<na;q++) S[q*r+c]=(q==c)+e[Ac[q]]; for(int q=0;q<nr;q++){ double v=0; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*e[rhoi[q][z]]; S[(na+q)*r+c]=v; } }
    // changed rows are left out of the column part, so their full change sits in rho
    memcpy(Si,S,8*r*r); double det=1; for(int k=0;k<r;k++){ int p=k; for(int i=k+1;i<r;i++) if(fabs(Si[i*r+k])>fabs(Si[p*r+k])) p=i; piv[k]=p; if(p!=k){ det=-det; for(int j=0;j<r;j++) std::swap(Si[k*r+j],Si[p*r+j]); } double d=Si[k*r+k]; det*=d; if(d==0) return ratio=0; d=1/d; for(int i=k+1;i<r;i++){ double f=Si[i*r+k]*=d; for(int j=k+1;j<r;j++) Si[i*r+j]-=f*Si[k*r+j]; } }
    return ratio=det*exp(dj); }
  double cd[RX][2][4]; int cx0[RX],cx1[RX],rcl[4];
  // columns c and c + ncs of T U (or b T U): from per-site sums when they are kept, else row by row
  void columns(int c,const FT*T,const FT*A,FT*O){ FT*__restrict eu=O+(size_t)c*M,*__restrict ed=O+(size_t)(c+ncs)*M; const int j=csite[c],M_=M; if(cached){ const int x1=cx1[c],x0=cx0[c]; const FT*__restrict a1=A+((size_t)j*4+x1)*M,*__restrict b1=A+((size_t)(L+j)*4+x1)*M; const double*w=cd[c][0],*y=cd[c][1]; if(x0==x1){ const FT u=w[0]+w[1],v=w[2]+w[3],g=y[0]+y[1],h=y[2]+y[3];
#pragma omp simd
        for(int z=0;z<M_;z++){ eu[z]+=u*a1[z]+h*b1[z]; ed[z]+=v*a1[z]+g*b1[z]; } } else { const FT*__restrict a0=A+((size_t)j*4+x0)*M,*__restrict b0=A+((size_t)(L+j)*4+x0)*M; const FT u1=w[0],u0=w[1],v1=w[2],v0=w[3],g1=y[0],g0=y[1],h1=y[2],h0=y[3];
#pragma omp simd
        for(int z=0;z<M_;z++){ eu[z]+=u1*a1[z]+u0*a0[z]+h1*b1[z]+h0*b0[z]; ed[z]+=v1*a1[z]+v0*a0[z]+g1*b1[z]+g0*b0[z]; } } }
    for(size_t z=0;z<ck[c].size();z++){ const FT u=cu[c][z],v=cv[c][z],*t=T+(size_t)ck[c][z]*M;
#pragma omp simd
      for(int y=0;y<M_;y++){ eu[y]+=u*t[y]; ed[y]+=v*t[y]; } } }
  // sum of c * src[row] into the rows of dst, one source row at a time, in strips of columns
  struct Term{ int row,dst; FT c; }; std::vector<Term> tU,tQ; std::vector<int> cnt_; void bysource(std::vector<Term>&t,int nrow){ static thread_local std::vector<Term> o; cnt_.assign(nrow+1,0); for(auto&x:t) cnt_[x.row+1]++; for(int i=0;i<nrow;i++) cnt_[i+1]+=cnt_[i]; o.resize(t.size()); for(auto&x:t) o[cnt_[x.row]++]=x; t.swap(o); }
  void gather(const std::vector<Term>&t,const FT*src,FT*dst) const { { const int c0_=0,w_=M; const Term*e=t.data()+t.size(); for(const Term*p=t.data();p<e;){ const FT*__restrict a=src+(size_t)p->row*M+c0_; const Term*q=p+1; while(q<e&&q->row==p->row) q++; if(q<e) for(int i=0;i<M;i+=64/sizeof(FT)) __builtin_prefetch(src+(size_t)q->row*M+i);
          for(;p+1<q;p+=2){ FT*__restrict x=dst+(size_t)p[0].dst*M+c0_,*__restrict y=dst+(size_t)p[1].dst*M+c0_; const FT u=p[0].c,v=p[1].c;
#pragma omp simd
            for(int i=0;i<w_;i++){ x[i]+=u*a[i]; y[i]+=v*a[i]; } }
          if(p<q){ axpy(w_,p->c,a,dst+(size_t)p->dst*M+c0_); p++; } } } }
  // per-site sums for many moves away from one configuration: AT, AB: sum over rows of B T for each state of the site; RQ: (row an electron of spin t would have at i after a hop) Q
  void keep(){ const size_t sz=(size_t)2*L*4*M; AT.resize(sz); AB.resize(sz); RQ.resize((size_t)2*L*M); const int CB=M<=192?M:128; for(int c0_=0;c0_<M;c0_+=CB){ const int w_=std::min(CB,M-c0_);          // a strip of columns at a time stays in cache
      for(int t=0;t<2;t++) for(int j=0;j<L;j++){ for(int x=0;x<4;x++){ if(x==(s[j]^3)) continue; FT*a=&AT[((size_t)(t*L+j)*4+x)*M+c0_],*b=&AB[((size_t)(t*L+j)*4+x)*M+c0_]; std::fill(a,a+w_,FT(0)); std::fill(b,b+w_,FT(0));
          for(auto&q:rB[j]){ int i=q.first,k=idx[t*L+i]; if(k<0) continue; const double v=m->B[((size_t)(t*L+i)*KB+q.second)*8+4*(s[i]==3)+x]; if(v==0) continue; axpy(w_,v,&Tt[(size_t)k*M+c0_],a); axpy(w_,v,&Bt[(size_t)k*M+c0_],b); } } }
      for(int t=0;t<2;t++) for(int i=0;i<L;i++){ FT*o=&RQ[(size_t)(t*L+i)*M+c0_]; std::fill(o,o+w_,FT(0)); const int cl=rowclass(t,i); for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; double v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+s[j]]*D0[t*L+j]; axpy(w_,v,&Q[(size_t)(t*L+j)*M+c0_],o); axpy(w_,v*X[t*L+j],&Q[(size_t)((1-t)*L+j)*M+c0_],o); } } }
    cached=true; }
  int rowclass(int t,int i) const { return s[i]>>t&1 ? s[i]!=3 : s[i]>>(1-t)&1; }
  FT Vi[RX*RX]; void inv_s(){ static thread_local double V[RX*RX]; std::fill(V,V+r*r,0.0); for(int i=0;i<r;i++) V[i*r+i]=1; for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<r;j++) std::swap(V[k*r+j],V[piv[k]*r+j]);
    for(int i=0;i<r;i++) for(int k=0;k<i;k++){ const double f=Si[i*r+k]; for(int j=0;j<r;j++) V[i*r+j]-=f*V[k*r+j]; } for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++){ const double f=Si[i*r+k]; for(int j=0;j<r;j++) V[i*r+j]-=f*V[k*r+j]; } const double d=1/Si[i*r+i]; for(int j=0;j<r;j++) V[i*r+j]*=d; } for(int i=0;i<r*r;i++) Vi[i]=(FT)V[i]; }
  int piv[RX]; std::vector<int> ck[RX]; std::vector<double> cu[RX],cv[RX]; void pushc(int c,int k,double u,double v){ ck[c].push_back(k);cu[c].push_back(u);cv[c].push_back(v); }
  // the factor c0 + c.f at the proposed configuration; needs propose() just before
  double factor(){ tQ.clear(); memset(E1.data(),0,sizeof(FT)*(size_t)r*M); if(cached) for(int c=0;c<ncs;c++) columns(c,Bt.data(),AB.data(),E1.data()); else gather(tU,Bt.data(),E1.data()); for(int q=0;q<nr;q++) memcpy(&E1[(size_t)(na+q)*M],&Bt[(size_t)rk_[q]*M],sizeof(FT)*M);
    for(int q=0;q<na;q++) memcpy(&F[(size_t)q*M],&Q[(size_t)Ac[q]*M],sizeof(FT)*M); for(int q=0;q<nr;q++){ FT*f=&F[(size_t)(na+q)*M]; const int t=rnew[q]/L,i=rnew[q]%L; if(cached&&rcl[q]==rowclass(t,i)){ memcpy(f,&RQ[(size_t)rnew[q]*M],sizeof(FT)*M); for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; bool in=false; for(int c=0;c<ncs;c++) in|=csite[c]==j; if(!in) continue; double v=m->B[((size_t)(t*L+i)*KB+d)*8+4*rcl[q]+s[j]]*D0[t*L+j]; axpy(M,rhov[q][2*d]-v,&Q[(size_t)(t*L+j)*M],f); axpy(M,rhov[q][2*d+1]-v*X[t*L+j],&Q[(size_t)((1-t)*L+j)*M],f); } }
      else { memset(f,0,sizeof(FT)*M); for(size_t z=0;z<rhoi[q].size();z++) tQ.push_back({rhoi[q][z],na+q,(FT)rhov[q][z]}); } }
    if(!tQ.empty()){ bysource(tQ,M); gather(tQ,Q.data(),F.data()); }
    inv_s(); { static thread_local std::vector<FT> F1; F1.resize(F.size()); mul(r,M,r,Vi,r,F.data(),M,F1.data(),M); F.swap(F1); }
    memcpy(Gn.data(),Gl.data(),sizeof(FT)*Gl.size()); static thread_local std::vector<FT> pb; pb.resize((size_t)4*L); const int L_=L; for(int q=0;q<r;q+=4){ const int w=std::min(4,r-q); for(int d=0;d<ns;d++) for(int c=0;c<2;c++){ const FT*p[4],*f[4]; for(int z=0;z<4;z++){ const int y=z<w?q+z:q; FT*o=&pb[(size_t)z*L]; if(z<w){ if(d) perm(d,&E1[(size_t)y*M+c*L],o); else memcpy(o,&E1[(size_t)y*M+c*L],sizeof(FT)*L); } else std::fill(o,o+L,FT(0)); p[z]=o; f[z]=&F[(size_t)y*M]; }
      const FT*__restrict p0=p[0],*__restrict p1=p[1],*__restrict p2=p[2],*__restrict p3=p[3],*__restrict f0=f[0],*__restrict f1=f[1],*__restrict f2=f[2],*__restrict f3=f[3]; FT*__restrict o0=&Gn[(size_t)(4*d+2*c)*L],*__restrict o1=o0+L;
#pragma omp simd
      for(int i=0;i<L_;i++){ o0[i]+=p0[i]*f0[i]+p1[i]*f1[i]+p2[i]*f2[i]+p3[i]*f3[i]; o1[i]+=p0[i]*f0[L_+i]+p1[i]*f1[L_+i]+p2[i]*f2[L_+i]+p3[i]*f3[L_+i]; } } }
    int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; patch(st); csn=contract(Gn.data()); st[site[0]]=os[0];st[site[1]]=os[1]; patch(st); return c0+csn; }
  void accept(){ // after factor(): T' = T - (T U) S^-1 (P T), the same for b T; Q' = Q - (T U) S^-1 P Q
    static thread_local std::vector<FT> Y; Y.resize((size_t)r*N); for(int q=0;q<na;q++) for(int k=0;k<N;k++) Y[(size_t)q*N+k]=Tt[(size_t)k*M+Ac[q]]; for(int q=0;q<nr;q++) for(int k=0;k<N;k++){ double v=0; const FT*T=&Tt[(size_t)k*M]; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*T[rhoi[q][z]]; Y[(size_t)(na+q)*N+k]=v-(k==rk_[q]); }
    { static thread_local std::vector<FT> Y1; Y1.resize((size_t)r*N); mul(r,N,r,Vi,r,Y.data(),N,Y1.data(),N); Y.swap(Y1); }
    rk_update(N,M,r,-1.0,Y.data(),N,E0.data(),M,Tt.data(),M); rk_update(N,M,r,-1.0,Y.data(),N,E1.data(),M,Bt.data(),M); rk_update(M,M,r,-1.0,E0.data(),M,F.data(),M,Q.data(),M);
    Gl.swap(Gn); cs=csn; lpsi0+=log(fabs(ratio)); if(ratio<0) sg0=-sg0; for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ D0[t*L+csite[c]]=nD[t][c]; X[t*L+csite[c]]=nX[t][c]; }
    for(int q=0;q<nr;q++) idx[at[rk_[q]]]=-1; for(int q=0;q<nr;q++){ at[rk_[q]]=rnew[q]; idx[rnew[q]]=rk_[q]; } for(int e=0;e<2;e++){ int i=site[e]; double a=q_(ns_[e])-q_(os[e]),b=z_(ns_[e])-z_(os[e]),c=p_(ns_[e])-p_(os[e]); for(int j=0;j<L;j++){ fq[j]+=a*m->w[(size_t)i*L+j]; fs[j]+=b*m->u[(size_t)i*L+j]; fp[j]+=c*m->v[(size_t)i*L+j]; } s[i]=ns_[e]; } patch(s.data()); cached=false; since++; }
  double eloc(){ if(since>=60&&sizeof(FT)==4) rebuild(); if(!cached) keep(); double E=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<4;d++){ int j=m->nn[4*i+d]; if(s[j]>>t&1) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t),false); if(x!=0) E-=x*factor()/a; } return E; }
};
static double FLOOR=-1e300;
extern "C" {
void setfloor(double a){ FLOOR=a; }
void frun(const Par*mp,const double*coef,double c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*info){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); Rng r; memcpy(r.s,rng+4*q,32);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; double x; if(r.u()<pex){ int i=r.k(L),j=mp->nn[4*i+r.k(4)]; if(!((c.s[i]==1&&c.s[j]==2)||(c.s[i]==2&&c.s[j]==1))) continue; x=c.propose(i,j,c.s[j],c.s[i],true); } else { int k=r.k(c.N),t=c.at[k]/L,i=c.at[k]%L,j=mp->nn[4*i+r.k(4)]; if(c.s[j]>>t&1) continue; x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); }
        double q1=x*x; if(FLOOR>-1e299){ const double z0=exp(2*std::max(-300.0,std::min(300.0,c.lpsi0-FLOOR))); q1=(z0*x*x+1)/(z0+1); }      // first look at psi0^2 + floor^2, so chains do not stick where only psi0 is small
        if(!(r.u()<q1)) continue; double f=c.factor()/(c.c0+c.cs); if(!(r.u()<f*f*x*x/q1)) continue; acc++; c.accept(); if(c.since>=every){ double l=c.lpsi0,z=c.cs; c.rebuild(); drift=std::max(drift,std::max(fabs(l-c.lpsi0),fabs(z-c.cs)/fabs(c.c0+c.cs))); } } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,c.s.data(),L); if(ol) ol[(size_t)t*nc+q]=c.lpsi0+log(fabs(c.c0+c.cs)); if(oe){ oe[(size_t)t*nc+q]=c.eloc(); c.cached=false; } } memcpy(conf+(size_t)q*L,c.s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
}
