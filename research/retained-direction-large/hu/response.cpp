// Diagonal responses multiply the complete parent, including its linear backflow filter.
// The geometry is the periodic 8 by 8 square with site index 8*y+x.
static constexpr int WDIAG=10;
static void diag_features(const int8_t *s,double *o){
  int h[64],d[64],m[64],q[64],Q=0;
  for(int k=0;k<64;++k){
    h[k]=s[k]==0;d[k]=s[k]==3;
    int phase=((k%8+k/8)%2==0)?1:-1;
    m[k]=phase*((s[k]==1)-(s[k]==2));
    q[k]=d[k]-h[k]; Q+=phase*q[k];
  }
  std::fill(o,o+WDIAG,0.);
  for(int k=0;k<64;++k){
    auto a=[&](int i,int j){return ((k/8+j+8)%8)*8+((k%8+i+8)%8);};
    auto nn=[&](const int *v){return v[a(1,0)]+v[a(-1,0)]+v[a(0,1)]+v[a(0,-1)];};
    int sd=nn(d),sh=nn(h),sm=nn(m);
    o[0]+=h[k]*(sd==0);
    o[1]+=h[k]*(h[a(1,1)]+h[a(-1,1)]+h[a(1,-1)]+h[a(-1,-1)]);
    o[2]+=d[k]*sm*sm;
    o[3]+=h[k]*sm*sm;
    o[4]+=d[k]*(d[a(2,0)]+d[a(-2,0)]+d[a(0,2)]+d[a(0,-2)]);
    o[5]+=d[k]; o[6]+=m[k];
    o[7]+=d[k]*sh;
    o[8]+=d[k]*(sh==0);
  }
  o[9]=Q*Q;
}
extern "C" int wdiag(const Pars *q,const double *F,const RPar *rp,const double *coef,double c0,
                     int n,const int8_t *conf,double *features,double *hf,double *el){
  if(q->L!=64) return -1;
  Model m; *(Pars*)&m=*q; m.prep(); scipy_openblas_set_num_threads64_(1);
  int bad=0;
  #pragma omp parallel reduction(+:bad)
  {
    RChain c; c.start(&m,F,rp,coef,c0);
    #pragma omp for schedule(dynamic,1)
    for(int z=0;z<n;z++){
      auto row=conf+size_t(z)*64;
      memcpy(c.s.data(),row,64);
      if(!c.rebuild()){bad++;continue;}
      double *v=features+size_t(z)*WDIAG,*g=hf+size_t(z)*WDIAG;
      diag_features(row,v);
      double e=m.U*v[5];
      for(int t=0;t<WDIAG;t++)g[t]=e*v[t];
      int8_t adj[64]; memcpy(adj,row,64);
      c.moves([&](double r){
        double w=-r*c.factor()/(c.c0+c.cs);
        adj[c.a]=c.na; adj[c.b]=c.nb_;
        double u[WDIAG]; diag_features(adj,u);
        adj[c.a]=row[c.a]; adj[c.b]=row[c.b];
        for(int t=0;t<WDIAG;t++)g[t]+=w*u[t];
        e+=w;
      });
      el[z]=e;
    }
  }
  return bad;
}
