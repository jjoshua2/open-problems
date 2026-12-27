// Marshall + open spin Jastrow + 2x2 plaquette CPS + local-patch RBM, open square Heisenberg, S.S units.
#include <bits/stdc++.h>
using namespace std;
static uint64_t rs;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int n){ return (int)(rnd()%(uint64_t)n); }
static inline double logcosh(double x){ double a=fabs(x); return a + log1p(exp(-2*a)) - log(2.0); }

int L,N;
vector<int> sub;
void geometry(int L_){ L=L_; N=L*L; sub.resize(N); for(int x=0;x<L;x++) for(int y=0;y<L;y++) sub[x*L+y]=(x+y)&1; }
inline int X(int i){return i/L;} inline int Y(int i){return i%L;}

vector<pair<int,int>> bonds;
void make_bonds(){ bonds.clear(); for(int x=0;x<L;x++) for(int y=0;y<L;y++){ int i=x*L+y; if(x+1<L) bonds.push_back({i,(x+1)*L+y}); if(y+1<L) bonds.push_back({i,x*L+y+1}); } }

// ---- Jastrow table ----
vector<double> V; // N*N
// load Jastrow from previous format, rebuild V by pair keys
int RC=6, DC=3;
int siteclass(int i){ int dxe=min(X(i),L-1-X(i)), dye=min(Y(i),L-1-Y(i)); int a=min(dxe,dye), b=max(dxe,dye); return min(a,DC)*(DC+1)+min(b,DC); }
void load_jastrow(const string& fn){
  FILE* f=fopen(fn.c_str(),"r"); if(!f){ fprintf(stderr,"cannot open %s\n", fn.c_str()); exit(1);} 
  int L0,RC0,DC0,o0; size_t np; fscanf(f,"%d %d %d %d %zu",&L0,&RC0,&DC0,&o0,&np);
  double a1,a2,a3,a4; fscanf(f,"%lf %lf %lf %lf",&a1,&a2,&a3,&a4);
  map<tuple<int,int,int,int,int>,double> mp;
  for(size_t k=0;k<np;k++){ int kd,a,b,c,d; double v; fscanf(f,"%d %d %d %d %d %lf",&kd,&a,&b,&c,&d,&v); mp[{kd,a,b,c,d}]=v; }
  fclose(f); RC=RC0; DC=DC0;
  V.assign((size_t)N*N,0.0);
  int miss=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
    int dx=abs(X(i)-X(j)), dy=abs(Y(i)-Y(j)); int a=min(dx,dy), b=max(dx,dy);
    double v=0;
    if(max(dx,dy)<=RC){ int c1=siteclass(i), c2=siteclass(j); auto it=mp.find({1,a,b,min(c1,c2),max(c1,c2)}); if(it!=mp.end()) v=it->second; else { auto it2=mp.find({0,a,b,0,0}); if(it2!=mp.end()) v=it2->second; else miss++; } }
    else { auto it=mp.find({0,a,b,0,0}); if(it!=mp.end()) v=it->second; else { // shell absent for smaller source? 
        // try edge-class entries with same shell average not needed
        miss++; } }
    V[(size_t)i*N+j]=V[(size_t)j*N+i]=v;
  }
  fprintf(stderr,"jastrow loaded, missing %d\n", miss);
}

// ---- parameters of CPS and RBM ----
// plaquette classes: boundary flags of top-left
// plaquette id p = x*(L-1)+y, sites (x,y),(x+1,y),(x,y+1),(x+1,y+1)
int NP; // (L-1)^2
vector<int> pclass; int nPC=0;
int nPlqPar=0;
// RBM: centers = sites, filters NF, receptive radius RR (1 => 3x3)
int NF=2, RR=1;
vector<int> cclass; int nCC=0;
int rbmOffset=0, nPar=0;
// layout: [plaq params: pclass*16] [rbm bias: NF*nCC] [rbm weights: NF*nCC*(2RR+1)^2]
vector<double> P;

int envclass_plaq(int x,int y){
  int fl=0; if(x==0) fl|=1; if(x==L-2) fl|=2; if(y==0) fl|=4; if(y==L-2) fl|=8; return fl; // 16 possible, some impossible
}
int envclass_site(int i){
  int x=X(i), y=Y(i);
  int dx0=x, dx1=L-1-x, dy0=y, dy1=L-1-y;
  // encode distances to each side capped at RR
  auto cap=[&](int d){ return min(d, RR); };
  // orientation: distinguish sides
  return ((cap(dx0)*(RR+1)+cap(dx1))*(RR+1)+cap(dy0))*(RR+1)+cap(dy1);
}

void build_extra(){
  NP=(L-1)*(L-1);
  map<int,int> pm; pclass.assign(NP,0);
  for(int x=0;x<L-1;x++) for(int y=0;y<L-1;y++){ int e=envclass_plaq(x,y); if(!pm.count(e)){ int k=pm.size(); pm[e]=k; } pclass[x*(L-1)+y]=pm[e]; }
  nPC=pm.size(); nPlqPar=nPC*16;
  map<int,int> cm; cclass.assign(N,0);
  for(int i=0;i<N;i++){ int e=envclass_site(i); if(!cm.count(e)){ int k=cm.size(); cm[e]=k; } cclass[i]=cm[e]; }
  nCC=cm.size();
  rbmOffset=nPlqPar;
  nPar=nPlqPar + NF*nCC + NF*nCC*(2*RR+1)*(2*RR+1);
  P.assign(nPar, 0.0);
}
inline int W(){ return 2*RR+1; }
inline double rbm_bias(int f,int cc){ return P[rbmOffset + f*nCC + cc]; }
inline double rbm_w(int f,int cc,int dx,int dy){ return P[rbmOffset + NF*nCC + ((f*nCC+cc)*W() + (dx+RR))*W() + (dy+RR)]; }
inline int rbm_bias_idx(int f,int cc){ return rbmOffset + f*nCC + cc; }
inline int rbm_w_idx(int f,int cc,int dx,int dy){ return rbmOffset + NF*nCC + ((f*nCC+cc)*W() + (dx+RR))*W() + (dy+RR); }

struct St {
  vector<int8_t> s;
  vector<double> h; // jastrow fields
  vector<double> theta; // NF*N hidden preactivations
  void init(const vector<int8_t>& s0){
    s=s0; h.assign(N,0);
    for(int i=0;i<N;i++){ double t=0; const double* v=&V[(size_t)i*N]; for(int k=0;k<N;k++) if(k!=i) t+=v[k]*s[k]; h[i]=t; }
    theta.assign((size_t)NF*N,0);
    for(int f=0;f<NF;f++) for(int c=0;c<N;c++){
      double t=rbm_bias(f,cclass[c]);
      for(int dx=-RR;dx<=RR;dx++) for(int dy=-RR;dy<=RR;dy++){ int x=X(c)+dx, y=Y(c)+dy; if(x<0||y<0||x>=L||y>=L) continue; t+=rbm_w(f,cclass[c],dx,dy)*s[x*L+y]; }
      theta[f*N+c]=t;
    }
  }
  void flip(int a){
    int sa=s[a];
    const double* v=&V[(size_t)a*N];
    for(int i=0;i<N;i++) if(i!=a) h[i]-=2.0*v[i]*sa;
    // theta: hidden centers within RR of a
    for(int f=0;f<NF;f++) for(int dx=-RR;dx<=RR;dx++) for(int dy=-RR;dy<=RR;dy++){
      int x=X(a)-dx, y=Y(a)-dy; if(x<0||y<0||x>=L||y>=L) continue; int c=x*L+y;
      theta[f*N+c] += rbm_w(f,cclass[c],dx,dy)*(-2.0*sa);
    }
    s[a]=-sa;
  }
  double jastrow() const { double t=0; for(int i=0;i<N;i++) t+=s[i]*h[i]; return 0.5*t; }
  int plq_config(int x,int y) const {
    int c=0; int s00=s[x*L+y]>0, s10=s[(x+1)*L+y]>0, s01=s[x*L+y+1]>0, s11=s[(x+1)*L+y+1]>0;
    return s00 | (s10<<1) | (s01<<2) | (s11<<3);
  }
  double plaq() const { double t=0; for(int x=0;x<L-1;x++) for(int y=0;y<L-1;y++) t+=P[pclass[x*(L-1)+y]*16 + plq_config(x,y)]; return t; }
  double rbm() const { double t=0; for(size_t k=0;k<theta.size();k++) t+=logcosh(theta[k]); return t; }
  double logamp() const { return jastrow() + plaq() + rbm(); }
  int marshall_odd() const { int c=0; for(int i=0;i<N;i++) if(sub[i]==0 && s[i]<0) c++; return c&1; }
};

double deltaJ(const St& c, int a, int b){
  double t=c.s[a]*c.h[a] + c.s[b]*c.h[b];
  double t2=V[(size_t)a*N+b]*c.s[a]*c.s[b];
  return -2.0*t + 4.0*t2;
}

// log amplitude difference for flipping sites a and b (opposite spins exchange), using current state
double delta_logamp(const St& c, int a, int b){
  double d=deltaJ(c,a,b);
  // plaquettes affected: those containing a or b
  // enumerate candidate plaquettes
  int seen[16]; int ns=0;
  auto add=[&](int x,int y){ if(x<0||y<0||x>=L-1||y>=L-1) return; int id=x*(L-1)+y; for(int k=0;k<ns;k++) if(seen[k]==id) return; seen[ns++]=id; };
  for(int sx : {X(a)-1, X(a)}) for(int sy : {Y(a)-1, Y(a)}) add(sx,sy);
  for(int sx : {X(b)-1, X(b)}) for(int sy : {Y(b)-1, Y(b)}) add(sx,sy);
  auto bit=[&](int site, int flipped_a, int flipped_b){ int v=c.s[site]; if(site==flipped_a||site==flipped_b) v=-v; return v>0?1:0; };
  for(int k=0;k<ns;k++){
    int x=seen[k]/(L-1), y=seen[k]%(L-1);
    int oldc=c.plq_config(x,y);
    int sites[4]={x*L+y,(x+1)*L+y,x*L+y+1,(x+1)*L+y+1};
    int nc=0; for(int q=0;q<4;q++) nc |= bit(sites[q],a,b)<<q;
    int pc=pclass[seen[k]]*16;
    d += P[pc+nc]-P[pc+oldc];
  }
  // RBM: centers within RR of a or b
  vector<int> cs;
  auto addc=[&](int x,int y){ if(x<0||y<0||x>=L||y>=L) return; int id=x*L+y; for(int z:cs) if(z==id) return; cs.push_back(id); };
  for(int dx=-RR;dx<=RR;dx++) for(int dy=-RR;dy<=RR;dy++){ addc(X(a)+dx,Y(a)+dy); addc(X(b)+dx,Y(b)+dy); }
  for(int f=0;f<NF;f++) for(int cc : cs){
    double th=c.theta[f*N+cc];
    // change due to flips
    for(int site : {a,b}){
      int dx=X(cc)-X(site), dy=Y(cc)-Y(site); // weight offset from center to site is site - center = - (center - site)
      int ox=X(site)-X(cc), oy=Y(site)-Y(cc);
      if(abs(ox)>RR||abs(oy)>RR) continue;
      th += rbm_w(f,cclass[cc],ox,oy)*(-2.0*c.s[site]);
    }
    d += logcosh(th)-logcosh(c.theta[f*N+cc]);
  }
  return d;
}

double diag_energy(const vector<int8_t>& s){ double t=0; for(auto& b: bonds) t+=s[b.first]*s[b.second]; return 0.25*t; }

// signed ratio psi(x with a,b flipped)/psi(x) = marshall * exp(delta logamp)
double eloc(St& c){
  double E=diag_energy(c.s);
  for(auto& b: bonds){
    int i=b.first, j=b.second;
    if(c.s[i]==c.s[j]) continue;
    double r=-exp(delta_logamp(c,i,j)); // marshall flips sign for one bond
    E += 0.5*r;
  }
  return E;
}

void derivs(const St& c, vector<double>& O){
  O.assign(nPar, 0.0);
  for(int x=0;x<L-1;x++) for(int y=0;y<L-1;y++) O[pclass[x*(L-1)+y]*16 + c.plq_config(x,y)] += 1.0;
  for(int f=0;f<NF;f++) for(int cc=0;cc<N;cc++){
    double t=tanh(c.theta[f*N+cc]);
    O[rbm_bias_idx(f,cclass[cc])] += t;
    for(int dx=-RR;dx<=RR;dx++) for(int dy=-RR;dy<=RR;dy++){ int x=X(cc)+dx, y=Y(cc)+dy; if(x<0||y<0||x>=L||y>=L) continue; O[rbm_w_idx(f,cclass[cc],dx,dy)] += t*c.s[x*L+y]; }
  }
}

bool solve(vector<double>& A, vector<double>& b, int n){
  for(int k=0;k<n;k++){
    int piv=k; for(int i=k+1;i<n;i++) if(fabs(A[i*n+k])>fabs(A[piv*n+k])) piv=i;
    if(fabs(A[piv*n+k])<1e-300) return false;
    if(piv!=k){ for(int j=0;j<n;j++) swap(A[k*n+j],A[piv*n+j]); swap(b[k],b[piv]); }
    for(int i=k+1;i<n;i++){ double f=A[i*n+k]/A[k*n+k]; if(f==0) continue; for(int j=k;j<n;j++) A[i*n+j]-=f*A[k*n+j]; b[i]-=f*b[k]; }
  }
  for(int k=n-1;k>=0;k--){ double t=b[k]; for(int j=k+1;j<n;j++) t-=A[k*n+j]*b[j]; b[k]=t/A[k*n+k]; }
  return true;
}

void save_extra(const string& fn){
  FILE* f=fopen(fn.c_str(),"w");
  fprintf(f,"%d %d %d %d\n", L, NF, RR, nPar);
  for(double v: P) fprintf(f,"%.17g\n", v);
  fclose(f);
}
void load_extra(const string& fn){
  FILE* f=fopen(fn.c_str(),"r"); if(!f){ fprintf(stderr,"no extra\n"); exit(1);} 
  int L0,NF0,RR0,np; fscanf(f,"%d %d %d %d",&L0,&NF0,&RR0,&np);
  if(NF0!=NF || RR0!=RR){ fprintf(stderr,"extra shape mismatch\n"); exit(1);} 
  if(L0==L){ P.resize(nPar); for(int k=0;k<nPar;k++) fscanf(f,"%lf",&P[k]); }
  else {
    // transfer by class? classes depend on L only through impossible flags; class ids are assigned by map order of env codes, which is deterministic by insertion... insertion order depends on scan, same for any L>=2*RR+2.
    // Safer: store env codes. For now require same L or same class count.
    vector<double> tmp(np); for(int k=0;k<np;k++) fscanf(f,"%lf",&tmp[k]);
    if(np==nPar) P=tmp; else { fprintf(stderr,"cannot transfer extra np %d nPar %d\n", np, nPar); exit(1);} 
  }
  fclose(f);
}

double hill(vector<double> x){
  int n=x.size(); vector<double> y=x; nth_element(y.begin(), y.begin()+n/2, y.end()); double med=y[n/2];
  vector<double> d(n); for(int i=0;i<n;i++) d[i]=fabs(x[i]-med); sort(d.rbegin(), d.rend());
  auto h=[&](int k){ k=min(max(k,10), n-1); double ref=d[k]; if(ref<=0) return 1e9; double m=0; for(int i=0;i<k;i++) m+=log(d[i]/ref); m/=k; return m>0?1.0/m:1e9; };
  double a1=h((int)sqrt((double)n)); double a2=0.001*n>=50? h((int)(0.001*n)) : 1e9; return min(a1,a2);
}
void stats(const vector<double>& E, int nchains, const char* tag){
  int M=E.size(); double mean=0; for(double e:E) mean+=e; mean/=M;
  double var=0; for(double e:E) var+=(e-mean)*(e-mean); var/=(M-1);
  int per=M/nchains; double best=0; int bestb=1;
  for(int nb=1; nb<=per/2; nb*=2){
    int blen=per/nb; vector<double> bm;
    for(int ch=0; ch<nchains; ch++) for(int b=0;b<nb;b++){ double t=0; for(int k=0;k<blen;k++) t+=E[(size_t)ch*per + b*blen + k]; bm.push_back(t/blen); }
    double m2=0; for(double t:bm) m2+=t; m2/=bm.size();
    double v2=0; for(double t:bm) v2+=(t-m2)*(t-m2); v2/=(bm.size()-1);
    double se=sqrt(v2/bm.size()); if(se>best){ best=se; bestb=blen; }
  }
  printf("%s n %d mean_per_site %.8f se_block %.8f se_iid %.8f (block %d) hill %.3f var %.6g\n", tag, M, mean/N, best/N, sqrt(var/M)/N, bestb, hill(E), var);
  fflush(stdout);
}

vector<int8_t> rand_sz0(){
  vector<int8_t> s(N,1); vector<int> idx(N); iota(idx.begin(), idx.end(), 0);
  for(int k=N-1;k>0;k--) swap(idx[k], idx[irand(k+1)]);
  for(int k=0;k<N/2;k++) s[idx[k]]=-1;
  return s;
}

int main(int argc, char** argv){
  string mode=argv[1]; L=atoi(argv[2]); geometry(L); make_bonds();
  map<string,string> opt;
  for(int i=3;i<argc;i++){ string a=argv[i]; if(a.rfind("--",0)==0 && i+1<argc) opt[a.substr(2)]=argv[++i]; }
  auto geti=[&](string k,int d){ return opt.count(k)? atoi(opt[k].c_str()): d; };
  auto getd=[&](string k,double d){ return opt.count(k)? atof(opt[k].c_str()): d; };
  auto gets=[&](string k,string d){ return opt.count(k)? opt[k]: d; };
  NF=geti("nf",2); RR=geti("rr",1);
  load_jastrow(gets("jast","runs/p30_best.txt"));
  build_extra();
  if(opt.count("extra")) load_extra(opt["extra"]);
  else {
    // small random init so filters differ
    rs=12345; for(int k=0;k<10;k++) rnd();
    for(int k=rbmOffset;k<nPar;k++) P[k]=0.01*(urand()-0.5);
  }
  fprintf(stderr,"extra params %d (plaq %d, classes plaq %d site %d) NF %d RR %d\n", nPar, nPlqPar, nPC, nCC, NF, RR);

  if(mode=="sr"){
    int steps=geti("steps",100), nsamp=geti("samples",256), nchains=geti("chains",16), burn=geti("burn",100), thin=geti("thin",1), ckpt=geti("ckpt",10);
    double lr=getd("lr",0.05), lam=getd("lambda",0.01);
    uint64_t seed=geti("seed",1);
    string out=gets("out","extra.txt");
    vector<St> ch(nchains);
    rs=seed*777+1; for(int k=0;k<10;k++) rnd();
    vector<uint64_t> cseed(nchains); for(int c=0;c<nchains;c++) cseed[c]=rnd();
    for(int c=0;c<nchains;c++){ rs=cseed[c]; ch[c].init(rand_sz0()); for(int b=0;b<burn*N;b++){ int a,bb; do{a=irand(N);}while(ch[c].s[a]<0); do{bb=irand(N);}while(ch[c].s[bb]>0); double d=delta_logamp(ch[c],a,bb); if(log(urand()+1e-300)<2*d){ ch[c].flip(a); ch[c].flip(bb);} } cseed[c]=rs; }
    int Pn=nPar;
    for(int st=0; st<steps; st++){
      vector<vector<double>> Os; vector<double> Es;
      int acc=0, tr=0;
      for(int c=0;c<nchains;c++){
        rs=cseed[c];
        int per=nsamp/nchains;
        for(int m=0;m<per;m++){
          for(int t=0;t<thin*N;t++){ int a,bb; do{a=irand(N);}while(ch[c].s[a]<0); do{bb=irand(N);}while(ch[c].s[bb]>0); double d=delta_logamp(ch[c],a,bb); tr++; if(log(urand()+1e-300)<2*d){ ch[c].flip(a); ch[c].flip(bb); acc++; } }
          vector<double> O; derivs(ch[c],O); Os.push_back(O); Es.push_back(eloc(ch[c]));
        }
        cseed[c]=rs;
      }
      int M=Os.size();
      double Em=0; for(double e:Es) Em+=e; Em/=M;
      vector<double> Om(Pn,0); for(auto& O:Os) for(int k=0;k<Pn;k++) Om[k]+=O[k]; for(int k=0;k<Pn;k++) Om[k]/=M;
      vector<double> K((size_t)M*M), rhs(M);
      for(int i=0;i<M;i++){ rhs[i]=Es[i]-Em; for(int j=i;j<M;j++){ double t=0; for(int k=0;k<Pn;k++) t+=(Os[i][k]-Om[k])*(Os[j][k]-Om[k]); K[(size_t)i*M+j]=K[(size_t)j*M+i]=t; } }
      double trace=0; for(int i=0;i<M;i++) trace+=K[(size_t)i*M+i];
      for(int i=0;i<M;i++) K[(size_t)i*M+i]+=lam*trace/M + 1e-8;
      vector<double> w=rhs; solve(K,w,M);
      vector<double> dp(Pn,0);
      for(int i=0;i<M;i++) for(int k=0;k<Pn;k++) dp[k]+=(Os[i][k]-Om[k])*w[i];
      double mx=0; for(int k=0;k<Pn;k++) mx=max(mx, fabs(lr*dp[k]));
      double scale=mx>0.05? 0.05/mx : 1.0;
      for(int k=0;k<Pn;k++) P[k]-=lr*scale*dp[k];
      for(int c=0;c<nchains;c++) ch[c].init(ch[c].s);
      double var=0; for(double e:Es) var+=(e-Em)*(e-Em); var/=M;
      printf("step %d E/site %.7f var %.5g acc %.3f maxstep %.4f\n", st, Em/N, var, (double)acc/max(1,tr), mx); fflush(stdout);
      if((st+1)%ckpt==0) save_extra(out);
    }
    save_extra(out);
    return 0;
  }
  if(mode=="eval"){
    int nsamp=geti("samples",4096), nchains=geti("chains",16), burn=geti("burn",200), thin=geti("thin",2);
    uint64_t seed=geti("seed",1);
    vector<double> E; int acc=0,tr=0;
    rs=seed*31337+5; for(int k=0;k<10;k++) rnd();
    int per=nsamp/nchains;
    for(int c=0;c<nchains;c++){
      St sm; sm.init(rand_sz0());
      for(int b=0;b<burn*N;b++){ int a,bb; do{a=irand(N);}while(sm.s[a]<0); do{bb=irand(N);}while(sm.s[bb]>0); double d=delta_logamp(sm,a,bb); if(log(urand()+1e-300)<2*d){ sm.flip(a); sm.flip(bb);} }
      for(int m=0;m<per;m++){
        for(int t=0;t<thin*N;t++){ int a,bb; do{a=irand(N);}while(sm.s[a]<0); do{bb=irand(N);}while(sm.s[bb]>0); double d=delta_logamp(sm,a,bb); tr++; if(log(urand()+1e-300)<2*d){ sm.flip(a); sm.flip(bb); acc++; } }
        E.push_back(eloc(sm));
      }
    }
    stats(E, nchains, "eval");
    printf("acc %.4f\n", (double)acc/max(1,tr));
    return 0;
  }
  if(mode=="dump"){
    string cf=gets("configs","");
    FILE* f=fopen(cf.c_str(),"rb"); vector<int8_t> buf; int ch; while((ch=fgetc(f))!=EOF) buf.push_back((int8_t)ch); fclose(f);
    int nc=buf.size()/N;
    for(int k=0;k<nc;k++){
      St c; vector<int8_t> s(buf.begin()+(size_t)k*N, buf.begin()+(size_t)(k+1)*N); c.init(s);
      printf("%d logpsi %.15g %.15g eloc %.15g\n", k, c.logamp(), c.marshall_odd()? M_PI: 0.0, eloc(c));
    }
    return 0;
  }
  fprintf(stderr,"unknown mode\n");
  return 1;
}
