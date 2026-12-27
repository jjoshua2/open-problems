// Projected Fermi sea / pair determinant + Marshall + spin Jastrow for open square Heisenberg.
#include <bits/stdc++.h>
using namespace std;
static uint64_t rs;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int n){ return (int)(rnd()%(uint64_t)n); }

int L,N,n;
vector<int> sub;
inline int X(int i){return i/L;} inline int Y(int i){return i%L;}
vector<pair<int,int>> bonds;
vector<double> V;
vector<double> ORB; // n x N, orbital k, site i

int RC=6, DC=3;
int siteclass(int i){ int dxe=min(X(i),L-1-X(i)), dye=min(Y(i),L-1-Y(i)); int a=min(dxe,dye), b=max(dxe,dye); return min(a,DC)*(DC+1)+min(b,DC); }
void load_jastrow(const string& fn){
  FILE* f=fopen(fn.c_str(),"r"); if(!f){ fprintf(stderr,"cannot open jast\n"); exit(1);} 
  int L0,RC0,DC0,o0; size_t np; fscanf(f,"%d %d %d %d %zu",&L0,&RC0,&DC0,&o0,&np);
  double a1,a2,a3,a4; fscanf(f,"%lf %lf %lf %lf",&a1,&a2,&a3,&a4);
  map<tuple<int,int,int,int,int>,double> mp;
  for(size_t k=0;k<np;k++){ int kd,a,b,c,d; double v; fscanf(f,"%d %d %d %d %d %lf",&kd,&a,&b,&c,&d,&v); mp[{kd,a,b,c,d}]=v; }
  fclose(f); RC=RC0; DC=DC0;
  V.assign((size_t)N*N,0.0);
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
    int dx=abs(X(i)-X(j)), dy=abs(Y(i)-Y(j)); int a=min(dx,dy), b=max(dx,dy);
    double v=0;
    if(max(dx,dy)<=RC){ int c1=siteclass(i), c2=siteclass(j); auto it=mp.find({1,a,b,min(c1,c2),max(c1,c2)}); if(it!=mp.end()) v=it->second; else { auto it2=mp.find({0,a,b,0,0}); if(it2!=mp.end()) v=it2->second; } }
    else { auto it=mp.find({0,a,b,0,0}); if(it!=mp.end()) v=it->second; }
    V[(size_t)i*N+j]=V[(size_t)j*N+i]=v;
  }
}

void build_orbitals(double twist){
  // open-boundary particle-in-a-box modes, lowest n = N/2 by energy kx^2+ky^2
  vector<tuple<double,int,int>> modes;
  for(int nx=1;nx<=L;nx++) for(int ny=1;ny<=L;ny++) modes.push_back({(double)nx*nx+ny*ny + twist*nx, nx, ny});
  sort(modes.begin(), modes.end());
  // if degenerate at boundary, still take first n; twist breaks ties
  ORB.assign((size_t)n*N, 0.0);
  for(int k=0;k<n;k++){
    int nx=get<1>(modes[k]), ny=get<2>(modes[k]);
    for(int x=0;x<L;x++) for(int y=0;y<L;y++){
      double v=sin(M_PI*nx*(x+1)/(L+1))*sin(M_PI*ny*(y+1)/(L+1));
      ORB[(size_t)k*N + x*L+y]=v;
    }
    double nn=0; for(int i=0;i<N;i++) nn+=ORB[(size_t)k*N+i]*ORB[(size_t)k*N+i];
    nn=sqrt(nn); for(int i=0;i<N;i++) ORB[(size_t)k*N+i]/=nn;
  }
}

// invert n x n, return logabsdet and sign
bool invert(vector<double>& A, vector<double>& Inv, double& logabs, int& sign){
  vector<double> M=A; Inv.assign((size_t)n*n,0.0); for(int i=0;i<n;i++) Inv[(size_t)i*n+i]=1;
  logabs=0; sign=1;
  for(int c=0;c<n;c++){
    int p=c; for(int r=c+1;r<n;r++) if(fabs(M[(size_t)r*n+c])>fabs(M[(size_t)p*n+c])) p=r;
    if(fabs(M[(size_t)p*n+c])<1e-14) return false;
    if(p!=c){ for(int k=0;k<n;k++){ swap(M[(size_t)p*n+k], M[(size_t)c*n+k]); swap(Inv[(size_t)p*n+k], Inv[(size_t)c*n+k]); } sign=-sign; }
    double d=M[(size_t)c*n+c]; if(d<0) sign=-sign; logabs+=log(fabs(d));
    double invd=1.0/d;
    for(int k=0;k<n;k++){ M[(size_t)c*n+k]*=invd; Inv[(size_t)c*n+k]*=invd; }
    for(int r=0;r<n;r++) if(r!=c){ double f=M[(size_t)r*n+c]; if(f==0) continue; for(int k=0;k<n;k++){ M[(size_t)r*n+k]-=f*M[(size_t)c*n+k]; Inv[(size_t)r*n+k]-=f*Inv[(size_t)c*n+k]; } }
  }
  return true;
}

struct St {
  vector<int8_t> s;
  vector<double> h;
  vector<int> ups, dns;
  vector<int> row_of, col_of; // site -> row/col, -1 if not
  vector<double> Ku, Kd; // inverses of orbital matrices, rows orbitals, cols sites
  double logabs; int sign;
  bool ok;
  void build_mats(){
    ups.clear(); dns.clear();
    row_of.assign(N,-1); col_of.assign(N,-1);
    for(int i=0;i<N;i++){ if(s[i]>0){ row_of[i]=ups.size(); ups.push_back(i);} else { col_of[i]=dns.size(); dns.push_back(i);} }
    vector<double> Mu((size_t)n*n), Md((size_t)n*n);
    for(int k=0;k<n;k++) for(int a=0;a<n;a++){ Mu[(size_t)k*n+a]=ORB[(size_t)k*N+ups[a]]; Md[(size_t)k*n+a]=ORB[(size_t)k*N+dns[a]]; }
    double la1, la2; int sg1, sg2;
    bool oku = invert(Mu, Ku, la1, sg1); bool okd = invert(Md, Kd, la2, sg2); ok = oku && okd;
    logabs=la1+la2; sign=sg1*sg2;
  }
  void init(const vector<int8_t>& s0){
    s=s0; h.assign(N,0);
    for(int i=0;i<N;i++){ double t=0; const double* v=&V[(size_t)i*N]; for(int k=0;k<N;k++) if(k!=i) t+=v[k]*s[k]; h[i]=t; }
    build_mats();
  }
  double jastrow() const { double t=0; for(int i=0;i<N;i++) t+=s[i]*h[i]; return 0.5*t; }
  int marshall_odd() const { int c=0; for(int i=0;i<N;i++) if(sub[i]==0 && s[i]<0) c++; return c&1; }
  void flip_spin_only(int a){
    int sa=s[a]; const double* v=&V[(size_t)a*N];
    for(int i=0;i<N;i++) if(i!=a) h[i]-=2.0*v[i]*sa;
    s[a]=-sa;
  }
};

double deltaJ(const St& c, int a, int b){
  double t=c.s[a]*c.h[a]+c.s[b]*c.h[b];
  double t2=V[(size_t)a*N+b]*c.s[a]*c.s[b];
  return -2.0*t+4.0*t2;
}

// ratio of determinants when exchanging spins at a and b (opposite spins).
// Returns signed ratio of det_up*det_dn, and optionally applies the update.
// Up set loses the up site and gains the down site.
double det_ratio_exchange(St& c, int a, int b, bool apply){
  int upsite = c.s[a]>0 ? a : b;
  int dnsite = c.s[a]>0 ? b : a;
  int r = c.row_of[upsite];
  int col = c.col_of[dnsite];
  // up matrix: column r (site upsite) replaced by orbital values of dnsite
  // Our matrix rows are orbitals, columns are sites. So replacing a site is a COLUMN replacement.
  // ratio = sum_k ORB[k, new] * K[k, column]
  double ru=0, rd=0;
  for(int k=0;k<n;k++) ru += ORB[(size_t)k*N+dnsite] * c.Ku[(size_t)r*n + k];
  for(int k=0;k<n;k++) rd += ORB[(size_t)k*N+upsite] * c.Kd[(size_t)col*n + k];
  // columns are kept sorted by site index; replacing in place costs a permutation sign
  int ins_u=0; for(int t=0;t<n;t++) if(t!=r && c.ups[t]<dnsite) ins_u++;
  int ins_d=0; for(int t=0;t<n;t++) if(t!=col && c.dns[t]<upsite) ins_d++;
  double perm=1.0;
  if(((r-ins_u)&1)) perm=-perm;
  if(((col-ins_d)&1)) perm=-perm;
  double ratio = ru*rd*perm;
  if(apply){
    // column replacement update for Ku: column r replaced by u = ORB[:, dnsite]
    // M' = M + (u - oldcol) e_r^T
    // K' = K - (K u - e_r) K[r,:] / ratio
    auto update=[&](vector<double>& K, int rr, const double* u, double rat){
      vector<double> Ku_(n);
      for(int i=0;i<n;i++){ double t=0; for(int k=0;k<n;k++) t+=K[(size_t)i*n+k]*u[k]; Ku_[i]=t; }
      Ku_[rr]-=1.0;
      vector<double> row(n); for(int j=0;j<n;j++) row[j]=K[(size_t)rr*n+j];
      for(int i=0;i<n;i++) for(int j=0;j<n;j++) K[(size_t)i*n+j] -= Ku_[i]*row[j]/rat;
    };
    vector<double> u(n), v(n);
    for(int k=0;k<n;k++){ u[k]=ORB[(size_t)k*N+dnsite]; v[k]=ORB[(size_t)k*N+upsite]; }
    if(fabs(ru)>1e-300) update(c.Ku, r, u.data(), ru);
    if(fabs(rd)>1e-300) update(c.Kd, col, v.data(), rd);
    // update site lists
    c.ups[r]=dnsite; c.dns[col]=upsite;
    auto move_col=[&](vector<double>& K, vector<int>& sites, int from, int to){
      if(from==to) return;
      int step = to>from ? 1 : -1;
      for(int p=from; p!=to; p+=step){
        swap(sites[p], sites[p+step]);
        // swapping columns of M swaps rows of K
        for(int k=0;k<n;k++) swap(K[(size_t)p*n+k], K[(size_t)(p+step)*n+k]);
        c.sign = -c.sign; // each adjacent transposition flips determinant sign? tracked separately below
      }
    };
    // We track physical sign via sorted order; the column swaps change the stored determinant sign.
    // Simpler: recompute sign bookkeeping by not using stored sign for energies.
    move_col(c.Ku, c.ups, r, ins_u);
    move_col(c.Kd, c.dns, col, ins_d);
    c.row_of.assign(N,-1); c.col_of.assign(N,-1);
    for(int t=0;t<n;t++){ c.row_of[c.ups[t]]=t; c.col_of[c.dns[t]]=t; }
    c.logabs += log(fabs(ru))+log(fabs(rd));
    if(ru<0) c.sign=-c.sign;
    if(rd<0) c.sign=-c.sign;
    c.flip_spin_only(a); c.flip_spin_only(b);
  }
  return ratio;
}

double diag_energy(const vector<int8_t>& s){ double t=0; for(auto& b: bonds) t+= (double)s[b.first]*s[b.second]; return 0.25*t; }

int marshall_flip_odd(int i, int j){ int c=0; if(sub[i]==0) c++; if(sub[j]==0) c++; return c&1; }

double eloc(St& c){
  double E=diag_energy(c.s);
  for(auto& b: bonds){
    int i=b.first, j=b.second;
    if(c.s[i]==c.s[j]) continue;
    double rd=det_ratio_exchange(c,i,j,false);
    double rj=exp(deltaJ(c,i,j));
    double ms = marshall_flip_odd(i,j)? -1.0 : 1.0;
    E += 0.5 * ms * rd * rj;
  }
  return E;
}

double logamp(const St& c){ return c.logabs + c.jastrow(); }
int total_sign(const St& c){ int s=c.sign; if(c.marshall_odd()) s=-s; return s; }

double hill(vector<double> x){
  int m=x.size(); vector<double> y=x; nth_element(y.begin(), y.begin()+m/2, y.end()); double med=y[m/2];
  vector<double> d(m); for(int i=0;i<m;i++) d[i]=fabs(x[i]-med); sort(d.rbegin(), d.rend());
  auto h=[&](int k){ k=min(max(k,10), m-1); double ref=d[k]; if(ref<=0) return 1e9; double mm=0; for(int i=0;i<k;i++) mm+=log(d[i]/ref); mm/=k; return mm>0?1.0/mm:1e9; };
  double a1=h((int)sqrt((double)m)); double a2=0.001*m>=50? h((int)(0.001*m)) : 1e9; return min(a1,a2);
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
  for(int k=0;k<N/2;k++) s[idx[k]]=-1; return s;
}

int main(int argc, char** argv){
  string mode=argv[1]; L=atoi(argv[2]); N=L*L; n=N/2;
  sub.resize(N); for(int x=0;x<L;x++) for(int y=0;y<L;y++) sub[x*L+y]=(x+y)&1;
  bonds.clear(); for(int x=0;x<L;x++) for(int y=0;y<L;y++){ int i=x*L+y; if(x+1<L) bonds.push_back({i,(x+1)*L+y}); if(y+1<L) bonds.push_back({i,x*L+y+1}); }
  map<string,string> opt;
  for(int i=3;i<argc;i++){ string a=argv[i]; if(a.rfind("--",0)==0 && i+1<argc) opt[a.substr(2)]=argv[++i]; }
  auto geti=[&](string k,int d){ return opt.count(k)? atoi(opt[k].c_str()): d; };
  auto getd=[&](string k,double d){ return opt.count(k)? atof(opt[k].c_str()): d; };
  auto gets=[&](string k,string d){ return opt.count(k)? opt[k]: d; };
  if(opt.count("jast")) load_jastrow(opt["jast"]); else V.assign((size_t)N*N, 0.0);
  build_orbitals(getd("twist", 1e-6));

  if(mode=="eval"){
    int nsamp=geti("samples",1024), nchains=geti("chains",8), burn=geti("burn",40), thin=geti("thin",1);
    uint64_t seed=geti("seed",1);
    int rebuild=geti("rebuild",20);
    vector<double> E; int acc=0,tr=0, bad=0;
    rs=seed*31337+5; for(int k=0;k<10;k++) rnd();
    int per=max(1, nsamp/nchains);
    for(int c=0;c<nchains;c++){
      St sm; sm.init(rand_sz0());
      int since=0;
      auto propose=[&](bool measure)->bool{
        int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
        double rd=det_ratio_exchange(sm,a,b,false);
        double dJ=deltaJ(sm,a,b);
        double lp = 2.0*log(fabs(rd)+1e-300) + 2.0*dJ;
        tr++;
        if(log(urand()+1e-300) < lp){
          det_ratio_exchange(sm,a,b,true); acc++; since++;
          if(since>=rebuild){ sm.build_mats(); since=0; }
          return true;
        }
        return false;
      };
      for(int b=0;b<burn*N;b++) propose(false);
      for(int m=0;m<per;m++){
        for(int t=0;t<thin*N;t++) propose(true);
        if(!sm.ok) bad++;
        E.push_back(eloc(sm));
      }
    }
    stats(E, nchains, "eval");
    printf("acc %.4f bad %d\n", (double)acc/max(1,tr), bad);
    return 0;
  }
  if(mode=="dump"){
    string cf=gets("configs","");
    FILE* f=fopen(cf.c_str(),"rb"); vector<int8_t> buf; int ch; while((ch=fgetc(f))!=EOF) buf.push_back((int8_t)ch); fclose(f);
    int nc=buf.size()/N;
    for(int k=0;k<nc;k++){
      St c; vector<int8_t> s(buf.begin()+(size_t)k*N, buf.begin()+(size_t)(k+1)*N); c.init(s);
      printf("%d logpsi %.15g %.15g eloc %.15g ok %d\n", k, logamp(c), total_sign(c)<0? M_PI:0.0, eloc(c), (int)c.ok);
    }
    return 0;
  }
  if(mode=="checkupdate"){
    // compare updated inverse against rebuild after several exchanges
    rs=99; St sm; sm.init(rand_sz0());
    double worst=0;
    for(int t=0;t<30;t++){
      int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
      double r=det_ratio_exchange(sm,a,b,false);
      double before=sm.logabs; int sb=sm.sign;
      det_ratio_exchange(sm,a,b,true);
      double la=sm.logabs; int sg=sm.sign;
      sm.build_mats();
      worst=max(worst, fabs(la-sm.logabs));
      if(sg!=sm.sign) printf("sign mismatch at %d logabs upd %.6f rebuild %.6f\n", t, la, sm.logabs);
      (void)r; (void)before; (void)sb;
    }
    printf("worst logabs diff after updates %.3g\n", worst);
    return 0;
  }

  if(mode=="checkeloc"){
    rs=7; St sm; sm.init(rand_sz0());
    for(int t=0;t<40;t++){
      int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
      double rd=det_ratio_exchange(sm,a,b,false);
      if(fabs(rd)>1e-8) det_ratio_exchange(sm,a,b,true);
      if(t%5==0){
        double e1=eloc(sm);
        St cp=sm; cp.build_mats();
        double e2=eloc(cp);
        printf("t %d eloc updated %.10f rebuilt %.10f diff %.3g ok %d\n", t, e1, e2, fabs(e1-e2), (int)sm.ok);
      }
    }
    return 0;
  }

  fprintf(stderr,"unknown\n"); return 1;
}
