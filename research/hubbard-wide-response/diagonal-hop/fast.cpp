// Fast ratios for the response state of loc.cpp: psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)), f from the local entries of G = b Phi (R Phi)^-1 R g.
// A move changes R by U K-like terms of rank r (changed columns A: the sites whose field, gate or state changes, both spins; changed rows: moved electrons and
// electrons whose own site changes class):  R' = R + U P,  S = 1 + P Phi W^-1 U,  det W' = det W det S,
//      G' = G + (b Phi W^-1 U) S^-1 P (g - Phi W^-1 R g).           So no step grows with the number of electrons except the update after an accepted move.
#include <cstdio>
#include <cstdlib>
#include "loc.cpp"
// diagonal hopping: -t2 sum over the four diagonal neighbours dg; set by set_t2, zero otherwise. It enters the local energies only
static double T2=0; static std::vector<int> DG; extern "C" void set_t2(double t2,const int*dg,int n){ T2=t2; DG.assign(dg,dg+(t2!=0?n:0)); }
typedef double V8 __attribute__((vector_size(64)));
static const int RX=32;                 // most changed columns + rows
struct Fast { const Par*m; int L,N,M,KB,K,ns; std::vector<double> Tt,Bt,Q,Gl,D0,X,fq,fs,fp; std::vector<int8_t> s; std::vector<int> at,idx; double c0,cs,lpsi0; int sg0; W1 w; const double*cc; std::vector<double> cft;  // Tt,Bt: N x 2L; Q = g - Phi W^-1 R g; Gl[L][ns][4] = G[(j,sc),(i,sa)]
  std::vector<std::vector<std::pair<int,int>>> rnb,rB; int since=0;
  // move
  int nch,site[2],os[2],ns_[2]; int na,As[RX],Ac[RX]; int nr,rk_[4],rnew[4]; int r; double ratio; std::vector<double> E0,E1,F,Gn; double S[RX*RX],Si[RX*RX]; double nD[2][RX],nX[2][RX]; double csn; int csite[RX],ncs; std::vector<double> rho; std::vector<int> rhoi[4]; std::vector<double> rhov[4];
  void init(const Par*p,const double*coef,double c0_){ m=p;L=m->L;N=m->N;M=2*L;KB=m->KB;K=m->K;ns=m->ns;c0=c0_; tables(); w.init(L,N,KB); Tt.resize(N*M);Bt.resize(N*M);Q.resize(M*M);Gl.resize(4*L*ns);Gn=Gl;D0.resize(M);X.resize(M);fq.resize(L);fs.resize(L);fp.resize(L);s.resize(L);at.resize(N);idx.resize(M); E0.resize(RX*M);E1.resize(RX*M);F.resize(RX*M);
    rnb.assign(L,{});rB.assign(L,{}); for(int i=0;i<L;i++){ for(int d=0;d<K;d++) rnb[m->nb[i*K+d]].push_back({i,d}); for(int d=0;d<KB;d++) rB[m->nbB[i*KB+d]].push_back({i,d}); }
    cft.assign((size_t)m->ncl*m->nsh*16*16,0); static const int O[9]={0,7,14,21,28,38,44,54,64}; for(int y=0;y<m->ncl;y++) for(int h=0;h<m->nsh;h++) for(int a=0;a<4;a++) for(int b=0;b<4;b++){ const double*c=coef+(size_t)(y*m->nsh+h)*NTOT; double*o=&cft[(size_t)((y*m->nsh+h)*16+a*4+b)*16]; for(int e=0;e<9;e++) o[e]=c[O[e]+(e<4?EV[a][b]:(e==5||e==8)?OD[a][b]:AS[a][b])]; o[5]*=OS[a][b]; o[8]*=OS[a][b]; if(h){ for(int q=0;q<2;q++){ int t=q?FL[a]*4+FL[b]:a*4+b; o[9+3*q]=c[70+t]; o[10+3*q]=c[86+t]; o[11+3*q]=c[102+t]; } o[15]=c[118+AS[a][b]]; } }
  }
  double contract(const double*G,const int8_t*st) const { double z=0; const double*E=m->eta; for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m->nbS[i*ns+d]; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m->shS[ns+d]); const double*c=&cft[(size_t)((m->ycl[i]*m->nsh+m->shS[d])*16+st[i]*4+st[j])*16];
        const double nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ej=E[j],ee=E[i]*ej,p0=A[0]*B[0],p1=A[1]*B[2],p2=A[2]*B[1],p3=A[3]*B[3],q0=A[3]*B[0],q1=A[2]*B[2],q2=A[1]*B[1],q3=A[0]*B[3];
        z+=c[0]*(ni*nj-(p0+p1+p2+p3))+c[1]*(zi*zj-(p0-p1-p2+p3))+c[2]*(xi*xj-ee*(q0+q1+q2+q3))+c[3]*(-yi*yj-ee*(q0-q1-q2+q3))+c[4]*(ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]))+c[5]*(ni*zj-(p0-p1+p2-p3))+c[6]*ni+c[7]*xi+c[8]*zi;
        if(d) z+=c[9]*B[0]+c[10]*(B[0]*g0[3]-g0[2]*B[1])+c[11]*(B[0]*h[3]-B[2]*h[1])+c[12]*B[3]+c[13]*(B[3]*g0[0]-g0[1]*B[2])+c[14]*(B[3]*h[0]-B[1]*h[2])+c[15]*(B[0]*B[3]-B[2]*B[1]); } } return z; }
  static double q_(int x){return (x&1)+(x>>1)-1;} static double z_(int x){return (x&1)-(x>>1);} static double p_(int x){return x==0||x==3;}
  double fld(const double*h0,const double*h,int t,int i,const int8_t*st) const { double a=h0[(t*L+i)*4+st[i]]; for(int d=0;d<K;d++) a+=h[((size_t)(t*L+i)*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; return a; }
  bool refresh(){ place(s.data(),L,at.data()); return rebuild(); }
  bool rebuild(){ since=0; std::fill(idx.begin(),idx.end(),-1); for(int k=0;k<N;k++) idx[at[k]]=k; double x; lpsi0=eval(*m,s.data(),at.data(),w,sg0,nullptr,cc,&x); if(!(lpsi0>-1e299)) return false; for(int a=0;a<M;a++){ D0[a]=w.D0[a]; X[a]=w.X[a]; }   // at keeps its order, so the sign is that of the row order
    static thread_local std::vector<double> T,Rg,G; T.resize(M*N); Rg.assign(N*M,0); G.resize(M*M); gemm(0,0,M,N,N,m->Phi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Tt[k*M+a]=T[a*N+k]; 
    for(int k=0;k<N;k++) for(int d=0;d<KB;d++){ const double*gg=m->g+(size_t)w.rs[k*KB+d]*L; const double a=w.R[2*(k*KB+d)],b=w.R[2*(k*KB+d)+1]; double*o=&Rg[(size_t)k*M]; for(int j=0;j<L;j++){ o[j]+=a*gg[j]; o[L+j]+=b*gg[j]; } }
    gemm(0,0,M,M,N,T.data(),N,Rg.data(),M,G.data(),M); for(int a=0;a<M;a++) for(int b=0;b<M;b++) Q[a*M+b]=(a/L==b/L?m->g[(size_t)(a%L)*L+b%L]:0)-G[a*M+b];
    gemm(0,0,M,N,N,m->bPhi,N,w.Mi.data(),N,T.data(),N); for(int a=0;a<M;a++) for(int k=0;k<N;k++) Bt[k*M+a]=T[a*N+k];
    for(int i=0;i<L;i++) for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; for(int c=0;c<2;c++) for(int a=0;a<2;a++){ double v=0; const double*t=&T[(size_t)(c*L+j)*N]; for(int k=0;k<N;k++) v+=t[k]*Rg[(size_t)k*M+a*L+i]; Gl[4*(i*ns+d)+2*c+a]=v; } }
    for(int i=0;i<L;i++){ double a=0,b=0,c=0; for(int j=0;j<L;j++){ a+=m->w[i*L+j]*q_(s[j]); b+=m->u[i*L+j]*z_(s[j]); c+=m->v[i*L+j]*p_(s[j]); } fq[i]=a;fs[i]=b;fp[i]=c; }
    cs=contract(Gl.data(),s.data()); return true; }
  // sites a, b take the states na, nb: returns psi0(x') / psi0(x) (rows keep their order)
  double propose(int a,int b,int xa,int xb,bool swap){ site[0]=a;site[1]=b;os[0]=s[a];os[1]=s[b];ns_[0]=xa;ns_[1]=xb; int8_t*st=s.data(); ncs=0; csite[ncs++]=a; csite[ncs++]=b; for(int e=0;e<2;e++) for(auto&x:rnb[site[e]]){ bool seen=false; for(int c=0;c<ncs;c++) seen|=csite[c]==x.first; if(!seen) csite[ncs++]=x.first; }
    double dj=0; for(int e=0;e<2;e++){ int i=site[e]; dj-=m->t0[4*i+st[i]]; } auto tl=[&](){ double x=0; for(int c=0;c<ncs;c++){ int i=csite[c]; for(int d=0;d<K;d++) x+=m->t[((size_t)i*K+d)*16+4*st[i]+st[m->nb[i*K+d]]]; } return x; }; dj-=tl();
    st[a]=xa;st[b]=xb; for(int e=0;e<2;e++){ int i=site[e]; dj+=m->t0[4*i+st[i]]; } dj+=tl(); for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ nD[t][c]=exp(fld(m->h0,m->h,t,csite[c],st)); nX[t][c]=fld(m->e0,m->e,t,csite[c],st); } st[a]=os[0];st[b]=os[1];
    auto quad=[&](const double*W,const std::vector<double>&f,double da,double db){ return da*f[a]+db*f[b]+.5*(da*da*W[(size_t)a*L+a]+db*db*W[(size_t)b*L+b])+da*db*W[(size_t)a*L+b]; }; dj+=quad(m->w,fq,q_(xa)-q_(os[0]),q_(xb)-q_(os[1]))+quad(m->u,fs,z_(xa)-z_(os[0]),z_(xb)-z_(os[1]))+quad(m->v,fp,p_(xa)-p_(os[0]),p_(xb)-p_(os[1]));
    nr=0; for(int t=0;t<2;t++){ int oa=os[0]>>t&1,ob=os[1]>>t&1,za=xa>>t&1,zb=xb>>t&1; if(oa!=za){ int fr=oa?a:b,to=oa?b:a; rk_[nr]=idx[t*L+fr]; rnew[nr++]=t*L+to; } else { if(oa&&(os[0]==3)!=(xa==3)){ rk_[nr]=idx[t*L+a]; rnew[nr++]=t*L+a; } if(ob&&(os[1]==3)!=(xb==3)){ rk_[nr]=idx[t*L+b]; rnew[nr++]=t*L+b; } } }
    na=2*ncs; r=na+nr; if(r>RX||ncs>RX/2){ fprintf(stderr,"fast.cpp: field range too long\n"); abort(); } memset(E0.data(),0,sizeof(double)*r*M); auto ns1=[&](int j){return j==a?xa:j==b?xb:(int)st[j];};
    for(int c=0;c<ncs;c++){ ck[c].clear();cu[c].clear();cv[c].clear(); int j=csite[c]; Ac[c]=j; Ac[c+ncs]=L+j; int x0=st[j],x1=ns1(j); double*eu=&E0[(size_t)c*M],*ed=&E0[(size_t)(c+ncs)*M]; for(int t=0;t<2;t++){ double d0=D0[t*L+j],d1=nD[t][c],y0=d0*X[t*L+j],y1=d1*nX[t][c]; for(auto&x:rB[j]){ int i=x.first,k=idx[t*L+i]; if(k<0) continue; bool ch=false; for(int q=0;q<nr;q++) ch|=rk_[q]==k; if(ch) continue; const double*bb=m->B+((size_t)(t*L+i)*KB+x.second)*8+4*(st[i]==3); double b0=bb[x0],b1=bb[x1],same=b1*d1-b0*d0,mix=b1*y1-b0*y0; double u=t?mix:same,v=t?same:mix; pushc(c,k,u,v); const double*T=&Tt[(size_t)k*M];
#pragma omp simd
          for(int z=0;z<M;z++){ eu[z]+=u*T[z]; ed[z]+=v*T[z]; } } } }
    for(int q=0;q<nr;q++) memcpy(&E0[(size_t)(na+q)*M],&Tt[(size_t)rk_[q]*M],8*M);
    for(int q=0;q<nr;q++){ rhoi[q].clear();rhov[q].clear(); int t=rnew[q]/L,i=rnew[q]%L,cl=(i==a?xa:i==b?xb:st[i])==3; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d],c=-1; for(int e=0;e<ncs;e++) if(csite[e]==j) c=e; double dd=c<0?D0[t*L+j]:nD[t][c],xx=c<0?X[t*L+j]:nX[t][c],v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+ns1(j)]*dd; rhoi[q].push_back(t*L+j);rhov[q].push_back(v); rhoi[q].push_back((1-t)*L+j);rhov[q].push_back(v*xx); }
      int o=at[rk_[q]]; t=o/L;i=o%L;cl=st[i]==3; for(int d=0;d<KB;d++){ int j=m->nbB[i*KB+d]; double v=m->B[((size_t)(t*L+i)*KB+d)*8+4*cl+st[j]]*D0[t*L+j]; rhoi[q].push_back(t*L+j);rhov[q].push_back(-v); rhoi[q].push_back((1-t)*L+j);rhov[q].push_back(-v*X[t*L+j]); } }
    for(int c=0;c<r;c++){ const double*e=&E0[(size_t)c*M]; for(int q=0;q<na;q++) S[q*r+c]=(q==c)+e[Ac[q]]; for(int q=0;q<nr;q++){ double v=0; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*e[rhoi[q][z]]; S[(na+q)*r+c]=(na+q==c)+v; } }
    // changed rows are left out of the column part, so their full change sits in rho
    memcpy(Si,S,8*r*r); double det=1; for(int k=0;k<r;k++){ int p=k; for(int i=k+1;i<r;i++) if(fabs(Si[i*r+k])>fabs(Si[p*r+k])) p=i; piv[k]=p; if(p!=k){ det=-det; for(int j=0;j<r;j++) std::swap(Si[k*r+j],Si[p*r+j]); } double d=Si[k*r+k]; det*=d; if(d==0) return ratio=0; d=1/d; for(int i=k+1;i<r;i++){ double f=Si[i*r+k]*=d; for(int j=k+1;j<r;j++) Si[i*r+j]-=f*Si[k*r+j]; } }
    return ratio=det*exp(dj); }
  int piv[RX]; std::vector<int> ck[RX]; std::vector<double> cu[RX],cv[RX]; void pushc(int c,int k,double u,double v){ ck[c].push_back(k);cu[c].push_back(u);cv[c].push_back(v); }
  // the factor c0 + c.f at the proposed configuration; needs propose() just before
  double factor(){ memset(E1.data(),0,8*(size_t)r*M); for(int c=0;c<ncs;c++){ double*eu=&E1[(size_t)c*M],*ed=&E1[(size_t)(c+ncs)*M]; for(size_t z=0;z<ck[c].size();z++){ const double u=cu[c][z],v=cv[c][z],*T=&Bt[(size_t)ck[c][z]*M];
#pragma omp simd
        for(int y=0;y<M;y++){ eu[y]+=u*T[y]; ed[y]+=v*T[y]; } } } for(int q=0;q<nr;q++) memcpy(&E1[(size_t)(na+q)*M],&Bt[(size_t)rk_[q]*M],8*M);
    for(int q=0;q<na;q++) memcpy(&F[(size_t)q*M],&Q[(size_t)Ac[q]*M],8*M); for(int q=0;q<nr;q++){ double*f=&F[(size_t)(na+q)*M]; memset(f,0,8*M); for(size_t z=0;z<rhoi[q].size();z++){ const double v=rhov[q][z],*g=&Q[(size_t)rhoi[q][z]*M];
#pragma omp simd
        for(int y=0;y<M;y++) f[y]+=v*g[y]; } }
    for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<M;j++) std::swap(F[(size_t)k*M+j],F[(size_t)piv[k]*M+j]);
    auto ax=[&](int i,int k,double f){ double*a=&F[(size_t)i*M]; const double*b=&F[(size_t)k*M];
#pragma omp simd
      for(int j=0;j<M;j++) a[j]-=f*b[j]; };
    for(int i=0;i<r;i++) for(int k=0;k<i;k++) ax(i,k,Si[i*r+k]); for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++) ax(i,k,Si[i*r+k]); double d=1/Si[i*r+i],*a=&F[(size_t)i*M]; for(int j=0;j<M;j++) a[j]*=d; }
    // transpose to have the rank index innermost
    const int W=(r+7)&~7; static thread_local std::vector<double> buf; buf.resize((size_t)2*M*32+16); double*e=(double*)(((uintptr_t)buf.data()+63)&~(uintptr_t)63),*f=e+(size_t)M*32; for(int j=0;j<M;j++){ for(int q=0;q<r;q++){ e[j*32+q]=E1[(size_t)q*M+j]; f[j*32+q]=F[(size_t)q*M+j]; } for(int q=r;q<W;q++) e[j*32+q]=f[j*32+q]=0; }
    const int nv=W/8; for(int i=0;i<L;i++){ const V8*f0=(V8*)(f+(size_t)i*32),*f1=(V8*)(f+(size_t)(L+i)*32); for(int d=0;d<ns;d++){ int j=m->nbS[i*ns+d]; const V8*e0=(V8*)(e+(size_t)j*32),*e1=(V8*)(e+(size_t)(L+j)*32); V8 a={},b={},c={},g={}; for(int q=0;q<nv;q++){ a+=e0[q]*f0[q]; b+=e0[q]*f1[q]; c+=e1[q]*f0[q]; g+=e1[q]*f1[q]; } double*o=&Gn[4*(i*ns+d)]; const double*p=&Gl[4*(i*ns+d)]; auto h=[](V8 x){return x[0]+x[1]+x[2]+x[3]+x[4]+x[5]+x[6]+x[7];}; o[0]=p[0]+h(a);o[1]=p[1]+h(b);o[2]=p[2]+h(c);o[3]=p[3]+h(g); } }
    int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; csn=contract(Gn.data(),st); st[site[0]]=os[0];st[site[1]]=os[1]; return c0+csn; }
  void accept(){ // after factor(): T' = T - (T U) S^-1 (P T), the same for b T; Q' = Q - (T U) S^-1 P Q
    static thread_local std::vector<double> Y; Y.resize((size_t)r*N); for(int q=0;q<na;q++) for(int k=0;k<N;k++) Y[(size_t)q*N+k]=Tt[(size_t)k*M+Ac[q]]; for(int q=0;q<nr;q++) for(int k=0;k<N;k++){ double v=0; const double*T=&Tt[(size_t)k*M]; for(size_t z=0;z<rhoi[q].size();z++) v+=rhov[q][z]*T[rhoi[q][z]]; Y[(size_t)(na+q)*N+k]=v; }
    for(int k=0;k<r;k++) if(piv[k]!=k) for(int j=0;j<N;j++) std::swap(Y[(size_t)k*N+j],Y[(size_t)piv[k]*N+j]); auto ax=[&](int i,int k,double f){ for(int j=0;j<N;j++) Y[(size_t)i*N+j]-=f*Y[(size_t)k*N+j]; }; for(int i=0;i<r;i++) for(int k=0;k<i;k++) ax(i,k,Si[i*r+k]); for(int i=r-1;i>=0;i--){ for(int k=i+1;k<r;k++) ax(i,k,Si[i*r+k]); double d=1/Si[i*r+i]; for(int j=0;j<N;j++) Y[(size_t)i*N+j]*=d; }
    scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E0.data(),M,1.0,Tt.data(),M); scipy_cblas_dgemm64_(101,112,111,N,M,r,-1.0,Y.data(),N,E1.data(),M,1.0,Bt.data(),M); scipy_cblas_dgemm64_(101,112,111,M,M,r,-1.0,E0.data(),M,F.data(),M,1.0,Q.data(),M);
    Gl.swap(Gn); cs=csn; lpsi0+=log(fabs(ratio)); if(ratio<0) sg0=-sg0; for(int c=0;c<ncs;c++) for(int t=0;t<2;t++){ D0[t*L+csite[c]]=nD[t][c]; X[t*L+csite[c]]=nX[t][c]; }
    for(int q=0;q<nr;q++) idx[at[rk_[q]]]=-1; for(int q=0;q<nr;q++){ at[rk_[q]]=rnew[q]; idx[rnew[q]]=rk_[q]; } for(int e=0;e<2;e++){ int i=site[e]; double a=q_(ns_[e])-q_(os[e]),b=z_(ns_[e])-z_(os[e]),c=p_(ns_[e])-p_(os[e]); for(int j=0;j<L;j++){ fq[j]+=a*m->w[(size_t)i*L+j]; fs[j]+=b*m->u[(size_t)i*L+j]; fp[j]+=c*m->v[(size_t)i*L+j]; } s[i]=ns_[e]; } since++; }
  double eloc(){ double E=0; for(int i=0;i<L;i++) E+=m->U*(s[i]==3); const double a=c0+cs; for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(s[i]>>t&1) for(int d=0;d<(T2!=0?8:4);d++){ int j=d<4?m->nn[4*i+d]:DG[4*i+d-4]; if(s[j]>>t&1) continue; double x=propose(i,j,s[i]^(1<<t),s[j]^(1<<t),false); if(x!=0) E-=(d<4?1.0:T2)*x*factor()/a; } return E; }
};
extern "C" {
void frun(const Par*mp,const double*coef,double c0,int nc,int8_t*conf,uint64_t*rng,int burn,int ns,int thin,double pex,int every,int8_t*oc,double*oe,double*ol,double*info){ const int L=mp->L; double acc=0,prop=0,drift=0; scipy_openblas_set_num_threads64_(1);
#pragma omp parallel for schedule(dynamic,1) reduction(+:acc,prop) reduction(max:drift)
  for(int q=0;q<nc;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,c0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); Rng r; memcpy(r.s,rng+4*q,32);
    auto sweep=[&](){ for(int it=0;it<L;it++){ prop++; double x; if(r.u()<pex){ int i=r.k(L),j=mp->nn[4*i+r.k(4)]; if(!((c.s[i]==1&&c.s[j]==2)||(c.s[i]==2&&c.s[j]==1))) continue; x=c.propose(i,j,c.s[j],c.s[i],true); } else { int k=r.k(c.N),t=c.at[k]/L,i=c.at[k]%L,j=mp->nn[4*i+r.k(4)]; if(c.s[j]>>t&1) continue; x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); }
        if(!(r.u()<x*x)) continue; double f=c.factor()/(c.c0+c.cs); if(!(r.u()<f*f)) continue; acc++; c.accept(); if(c.since>=every){ double l=c.lpsi0,z=c.cs; c.rebuild(); drift=std::max(drift,std::max(fabs(l-c.lpsi0),fabs(z-c.cs)/fabs(c.c0+c.cs))); } } };
    for(int i=0;i<burn;i++) sweep(); for(int t=0;t<ns;t++){ for(int i=0;i<thin;i++) sweep(); if(oc) memcpy(oc+((size_t)t*nc+q)*L,c.s.data(),L); if(ol) ol[(size_t)t*nc+q]=c.lpsi0+log(fabs(c.c0+c.cs)); if(oe) oe[(size_t)t*nc+q]=c.eloc(); } memcpy(conf+(size_t)q*L,c.s.data(),L); memcpy(rng+4*q,r.s,32); }
  info[0]=acc/prop; info[1]=drift; }
// raw features at x (f0) and the sum over x' of H_xx' psi0(x')/psi0(x) f(x') (fh, diagonal included), e0: local energy of psi0 alone. Same layout as loc.cpp
static void scatter(const Par&m,const double*G,const int8_t*st,double*f){ const int L=m.L,ns=m.ns; const double*E=m.eta; static const int O[9]={0,7,14,21,28,38,44,54,64}; memset(f,0,sizeof(double)*rk(&m)); for(int i=0;i<L;i++){ const double*g0=G+4*i*ns; const double ni=g0[0]+g0[3],zi=g0[0]-g0[3],xi=E[i]*(g0[2]+g0[1]),yi=E[i]*(g0[2]-g0[1]); for(int d=0;d<ns;d++){ const int j=m.nbS[i*ns+d],si=st[i],sj=st[j]; const double*B=G+4*(i*ns+d),*h=G+4*j*ns,*A=G+4*(j*ns+m.shS[ns+d]); double*o=f+(size_t)(m.ycl[i]*m.nsh+m.shS[d])*NTOT;
      const double nj=h[0]+h[3],zj=h[0]-h[3],xj=E[j]*(h[2]+h[1]),yj=E[j]*(h[2]-h[1]),ej=E[j],ee=E[i]*ej,p0=A[0]*B[0],p1=A[1]*B[2],p2=A[2]*B[1],p3=A[3]*B[3],q0=A[3]*B[0],q1=A[2]*B[2],q2=A[1]*B[1],q3=A[0]*B[3],os=OS[si][sj]; const int ev=EV[si][sj],as=AS[si][sj],od=OD[si][sj];
      o[ev]+=ni*nj-(p0+p1+p2+p3); o[7+ev]+=zi*zj-(p0-p1-p2+p3); o[14+ev]+=xi*xj-ee*(q0+q1+q2+q3); o[21+ev]+=-yi*yj-ee*(q0-q1-q2+q3); o[28+as]+=ni*xj-ej*(A[1]*B[0]+A[0]*B[2]+A[3]*B[1]+A[2]*B[3]); o[38+od]+=os*(ni*zj-(p0-p1+p2-p3)); o[44+as]+=ni; o[54+as]+=xi; o[64+od]+=os*zi;
      if(d){ int a=si*4+sj,b=FL[si]*4+FL[sj]; o[70+a]+=B[0]; o[86+a]+=B[0]*g0[3]-g0[2]*B[1]; o[102+a]+=B[0]*h[3]-B[2]*h[1]; o[70+b]+=B[3]; o[86+b]+=B[3]*g0[0]-g0[1]*B[2]; o[102+b]+=B[3]*h[0]-B[1]*h[2]; o[118+as]+=B[0]*B[3]-B[2]*B[1]; } } } (void)O; }
void ffeat(const Par*mp,const double*coef,int n,const int8_t*conf,float*f0,float*fh,double*e0){ const int L=mp->L,P=rk(mp); scipy_openblas_set_num_threads64_(1); tables();
#pragma omp parallel for schedule(dynamic,1)
  for(int q=0;q<n;q++){ static thread_local Fast c; c.cc=coef; c.init(mp,coef,1.0); std::copy(conf+(size_t)q*L,conf+(size_t)(q+1)*L,c.s.begin()); c.refresh(); std::vector<double> f(P),h(P); scatter(*mp,c.Gl.data(),c.s.data(),f.data()); double U=0; for(int i=0;i<L;i++) U+=mp->U*(c.s[i]==3); double E=U; for(int k=0;k<P;k++){ f0[(size_t)q*P+k]=(float)f[k]; h[k]=U*f[k]; } std::vector<int8_t> y(c.s);
    for(int t=0;t<2;t++) for(int i=0;i<L;i++) if(c.s[i]>>t&1) for(int d=0;d<(T2!=0?8:4);d++){ int j=d<4?mp->nn[4*i+d]:DG[4*i+d-4]; if(c.s[j]>>t&1) continue; double x=c.propose(i,j,c.s[i]^(1<<t),c.s[j]^(1<<t),false); if(x==0) continue; c.factor(); if(d>3) x*=T2; y[i]^=1<<t; y[j]^=1<<t; scatter(*mp,c.Gn.data(),y.data(),f.data()); y[i]^=1<<t; y[j]^=1<<t; E-=x; for(int k=0;k<P;k++) h[k]-=x*f[k]; } e0[q]=E; for(int k=0;k<P;k++) fh[(size_t)q*P+k]=(float)h[k]; } }
}
