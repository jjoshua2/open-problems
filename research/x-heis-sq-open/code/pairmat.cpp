// |det f[up, down]| * Marshall * spin Jastrow for open square Heisenberg.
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
vector<double> V, F;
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
void load_F(const string& fn){
  FILE* f=fopen(fn.c_str(),"rb"); if(!f){fprintf(stderr,"cannot open F\n"); exit(1);}
  F.assign((size_t)N*N,0);
  size_t got=fread(F.data(), sizeof(double), (size_t)N*N, f);
  fclose(f);
  if(got!=(size_t)N*N){ fprintf(stderr,"short F %zu\n", got); exit(1);} }
bool invert(const vector<double>& A, vector<double>& Inv, double& logabs){
  vector<double> M=A; Inv.assign((size_t)n*n,0.0); for(int i=0;i<n;i++) Inv[(size_t)i*n+i]=1;
  logabs=0;
  for(int c=0;c<n;c++){
    int p=c; for(int r=c+1;r<n;r++) if(fabs(M[(size_t)r*n+c])>fabs(M[(size_t)p*n+c])) p=r;
    if(fabs(M[(size_t)p*n+c])<1e-14) return false;
    if(p!=c){ for(int k=0;k<n;k++){ swap(M[(size_t)p*n+k], M[(size_t)c*n+k]); swap(Inv[(size_t)p*n+k], Inv[(size_t)c*n+k]); } }
    double d=M[(size_t)c*n+c]; logabs+=log(fabs(d));
    double invd=1.0/d;
    for(int k=0;k<n;k++){ M[(size_t)c*n+k]*=invd; Inv[(size_t)c*n+k]*=invd; }
    for(int r=0;r<n;r++) if(r!=c){ double f=M[(size_t)r*n+c]; if(f==0) continue; for(int k=0;k<n;k++){ M[(size_t)r*n+k]-=f*M[(size_t)c*n+k]; Inv[(size_t)r*n+k]-=f*Inv[(size_t)c*n+k]; } }
  }
  return true;
}
struct St {
  vector<int8_t> s;
  vector<double> h;
  vector<int> ups, dns, row_of, col_of;
  vector<double> K;
  double logabs; bool ok;
  void build(){
    ups.clear(); dns.clear();
    row_of.assign(N,-1); col_of.assign(N,-1);
    for(int i=0;i<N;i++){ if(s[i]>0){ row_of[i]=(int)ups.size(); ups.push_back(i);} else { col_of[i]=(int)dns.size(); dns.push_back(i);} }
    vector<double> M((size_t)n*n);
    for(int a=0;a<n;a++) for(int b=0;b<n;b++) M[(size_t)a*n+b]=F[(size_t)ups[a]*N+dns[b]];
    ok=invert(M,K,logabs);
  }
  void init(const vector<int8_t>& s0){
    s=s0; h.assign(N,0);
    for(int i=0;i<N;i++){ double t=0; for(int k=0;k<N;k++) if(k!=i) t+=V[(size_t)i*N+k]*s[k]; h[i]=t; }
    build();
  }
  double jastrow() const { double t=0; for(int i=0;i<N;i++) t+=s[i]*h[i]; return 0.5*t; }
  int marshall_odd() const { int c=0; for(int i=0;i<N;i++) if(sub[i]==0 && s[i]<0) c++; return c&1; }
  void flip_spin_only(int a){
    int sa=s[a];
    for(int i=0;i<N;i++) if(i!=a) h[i]-=2.0*V[(size_t)a*N+i]*sa;
    s[a]=-sa;
  }
};
double deltaJ(const St& c, int a, int b){
  double t=c.s[a]*c.h[a]+c.s[b]*c.h[b];
  double t2=V[(size_t)a*N+b]*c.s[a]*c.s[b];
  return -2.0*t+4.0*t2;
}
// signed determinant ratio for exchanging opposite spins at a,b. If apply, update.
double det_ratio_exchange(St& c, int a, int b, bool apply){
  if(!c.ok) return 0;
  int upsite = c.s[a]>0 ? a : b;
  int dnsite = c.s[a]>0 ? b : a;
  int r = c.row_of[upsite];
  int col = c.col_of[dnsite];
  // column replacement: column col becomes F[ups[row], upsite] for each row
  vector<double> cnew(n);
  for(int i=0;i<n;i++) cnew[i]=F[(size_t)c.ups[i]*N + upsite];
  double rc=0; for(int k=0;k<n;k++) rc += c.K[(size_t)col*n + k]*cnew[k];
  // build K' if needed, else compute row ratio from updated inverse formula without storing if not apply? Need K' for row ratio.
  vector<double> Kp((size_t)n*n);
  vector<double> Kc(n), rowc(n);
  for(int i=0;i<n;i++){ double t=0; for(int k=0;k<n;k++) t+=c.K[(size_t)i*n+k]*cnew[k]; Kc[i]=t; }
  Kc[col]-=1.0;
  for(int j=0;j<n;j++) rowc[j]=c.K[(size_t)col*n+j];
  if(fabs(rc)<1e-300){
    if(apply){ c.flip_spin_only(a); c.flip_spin_only(b); c.build(); }
    return 0;
  }
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) Kp[(size_t)i*n+j]=c.K[(size_t)i*n+j] - Kc[i]*rowc[j]/rc;
  // row replacement: row r becomes F[dnsite, current down sites], where column col now holds upsite
  vector<double> rnew(n);
  for(int j=0;j<n;j++){
    int ds = (j==col)? upsite : c.dns[j];
    rnew[j]=F[(size_t)dnsite*N + ds];
  }
  double rr=0; for(int k=0;k<n;k++) rr += rnew[k]*Kp[(size_t)k*n + r];
  double ratio=rc*rr;
  if(apply){
    if(fabs(rr)<1e-300){ c.flip_spin_only(a); c.flip_spin_only(b); c.ups[r]=dnsite; c.dns[col]=upsite; c.row_of[upsite]=-1; c.col_of[dnsite]=-1; c.row_of[dnsite]=r; c.col_of[upsite]=col; c.build(); return ratio; }
    // update inverse for row replacement
    vector<double> Kr(n), colr(n);
    for(int j=0;j<n;j++){ double t=0; for(int k=0;k<n;k++) t+=rnew[k]*Kp[(size_t)k*n+j]; Kr[j]=t; }
    Kr[r]-=1.0;
    for(int i=0;i<n;i++) colr[i]=Kp[(size_t)i*n+r];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) c.K[(size_t)i*n+j]=Kp[(size_t)i*n+j] - colr[i]*Kr[j]/rr;
    c.ups[r]=dnsite; c.dns[col]=upsite;
    c.row_of[upsite]=-1; c.col_of[dnsite]=-1;
    c.row_of[dnsite]=r; c.col_of[upsite]=col;
    c.logabs += log(fabs(ratio)+1e-300);
    c.flip_spin_only(a); c.flip_spin_only(b);
  }
  return ratio;
}
double diag_energy(const vector<int8_t>& s){ double t=0; for(auto& b: bonds) t+=(double)s[b.first]*s[b.second]; return 0.25*t; }
int marshall_flip_odd(int i, int j){ int c=0; if(sub[i]==0) c++; if(sub[j]==0) c++; return c&1; }
double eloc(St& c){
  double E=diag_energy(c.s);
  for(auto& b: bonds){
    int i=b.first, j=b.second;
    if(c.s[i]==c.s[j]) continue;
    double rd=det_ratio_exchange(c,i,j,false);
    double rj=exp(deltaJ(c,i,j));
    double ms=marshall_flip_odd(i,j)? -1.0 : 1.0;
    E += 0.5 * ms * fabs(rd) * rj;
  }
  return E;
}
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
  for(int x=0;x<L;x++) for(int y=0;y<L;y++){ int i=x*L+y; if(x+1<L) bonds.push_back({i,(x+1)*L+y}); if(y+1<L) bonds.push_back({i,x*L+y+1}); }
  map<string,string> opt;
  for(int i=3;i<argc;i++){ string a=argv[i]; if(a.rfind("--",0)==0 && i+1<argc) opt[a.substr(2)]=argv[++i]; }
  auto geti=[&](string k,int d){ return opt.count(k)? atoi(opt[k].c_str()): d; };
  auto gets=[&](string k,string d){ return opt.count(k)? opt[k]: d; };
  if(opt.count("jast")) load_jastrow(opt["jast"]); else V.assign((size_t)N*N, 0.0);
  load_F(gets("F","F.bin"));
  if(mode=="exact"){
    // only for small L: enumerate
    vector<int> sites(N); iota(sites.begin(), sites.end(), 0);
    vector<int> comb(n);
    // generate combinations of down sites
    vector<double> amp; vector<vector<int8_t>> cfgs;
    vector<int> pick(n);
    function<void(int,int)> gen=[&](int start, int k){
      if(k==n){
        vector<int8_t> s(N,1);
        for(int t=0;t<n;t++) s[pick[t]]=-1;
        St c; c.init(s);
        double la=c.logabs + c.jastrow();
        double ms=c.marshall_odd()? -1.0:1.0;
        amp.push_back(ms*exp(la));
        cfgs.push_back(s);
        return;
      }
      for(int i=start;i<=N-(n-k);i++){ pick[k]=i; gen(i+1,k+1); }
    };
    gen(0,0);
    int D=amp.size();
    map<vector<int8_t>,int> id; for(int k=0;k<D;k++) id[cfgs[k]]=k;
    double num=0, den=0;
    for(int k=0;k<D;k++){
      double E=diag_energy(cfgs[k]);
      for(auto& b: bonds){
        int i=b.first,j=b.second;
        if(cfgs[k][i]==cfgs[k][j]) continue;
        auto s2=cfgs[k]; swap(s2[i], s2[j]);
        E += 0.5 * amp[id[s2]]/amp[k];
      }
      num += amp[k]*amp[k]*E; den += amp[k]*amp[k];
    }
    printf("exact configs %d E/site %.12f\n", D, num/den/N);
    return 0;
  }
  if(mode=="check"){
    rs=7; St sm; sm.init(rand_sz0());
    double worst=0;
    for(int t=0;t<40;t++){
      int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
      double r=det_ratio_exchange(sm,a,b,false);
      double before=sm.logabs;
      det_ratio_exchange(sm,a,b,true);
      double updated=sm.logabs;
      St cp; cp.init(sm.s);
      double err=fabs((updated-before) - log(fabs(r)+1e-300));
      double err2=fabs(cp.logabs-updated);
      worst=max(worst, max(err, err2));
      // local energy vs explicit
    }
    printf("worst log ratio/rebuild err %.3e ok %d\n", worst, (int)sm.ok);
    // eloc check
    double e1=eloc(sm);
    double E=diag_energy(sm.s);
    double base=sm.logabs+sm.jastrow();
    for(auto& b: bonds){
      int i=b.first,j=b.second;
      if(sm.s[i]==sm.s[j]) continue;
      St cp=sm; cp.flip_spin_only(i); cp.flip_spin_only(j); cp.build();
      double ms=marshall_flip_odd(i,j)? -1:1;
      double ratio=ms*exp((cp.logabs+cp.jastrow())-base);
      E += 0.5*ratio;
    }
    printf("eloc update %.12f explicit %.12f diff %.3e\n", e1, E, fabs(e1-E));
    return 0;
  }
  if(mode=="eval"){
    int nsamp=geti("samples",1024), nchains=geti("chains",8), burn=geti("burn",40), thin=geti("thin",1);
    uint64_t seed=geti("seed",1);
    int rebuild=geti("rebuild",20);
    vector<double> E; int acc=0,tr=0,bad=0;
    rs=seed*31337+5; for(int k=0;k<10;k++) rnd();
    int per=max(1, nsamp/nchains);
    for(int c=0;c<nchains;c++){
      St sm; int tries=0;
      do { sm.init(rand_sz0()); tries++; } while(!sm.ok && tries<1000);
      int since=0;
      auto propose=[&](){
        int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
        double rd=det_ratio_exchange(sm,a,b,false);
        double dJ=deltaJ(sm,a,b);
        double lp=2.0*log(fabs(rd)+1e-300)+2.0*dJ;
        tr++;
        if(log(urand()+1e-300)<lp){
          det_ratio_exchange(sm,a,b,true); acc++; since++;
          if(since>=rebuild){ sm.build(); since=0; }
        }
      };
      for(int b=0;b<burn*N;b++) propose();
      for(int m=0;m<per;m++){
        for(int t=0;t<thin*N;t++) propose();
        if(!sm.ok) bad++;
        double ee=eloc(sm);
        if(getenv("TRACE")) fprintf(stderr, "chain %d sample %d eloc/site %.8f ok %d\n", c, m, ee/N, (int)sm.ok);
        E.push_back(ee);
      }
    }
    stats(E, nchains, "eval");
    printf("acc %.4f bad %d\n", (double)acc/max(1,tr), bad);
    return 0;
  }

  if(mode=="dump"){
    int nsamp=geti("samples",64), nchains=geti("chains",4), burn=geti("burn",6), thin=geti("thin",2);
    uint64_t seed=geti("seed",1);
    string out=gets("configs","cfg.bin");
    FILE* fo=fopen(out.c_str(),"wb");
    rs=seed*31337+5; for(int k=0;k<10;k++) rnd();
    int per=max(1, nsamp/nchains);
    int written=0;
    for(int c=0;c<nchains;c++){
      St sm; int tries=0; do { sm.init(rand_sz0()); tries++; } while(!sm.ok && tries<1000);
      auto propose=[&](){
        int a,b; do{a=irand(N);}while(sm.s[a]<0); do{b=irand(N);}while(sm.s[b]>0);
        double rd=det_ratio_exchange(sm,a,b,false);
        double dJ=deltaJ(sm,a,b);
        double lp=2.0*log(fabs(rd)+1e-300)+2.0*dJ;
        if(log(urand()+1e-300)<lp) det_ratio_exchange(sm,a,b,true);
      };
      for(int b=0;b<burn*N;b++) propose();
      for(int m=0;m<per;m++){
        for(int t=0;t<thin*N;t++) propose();
        sm.build();
        fwrite(sm.s.data(),1,N,fo);
        written++;
      }
    }
    fclose(fo);
    printf("dumped %d\n", written);
    return 0;
  }
  if(mode=="scan1"){
    string cf=gets("configs","");
    FILE* f=fopen(cf.c_str(),"rb"); vector<int8_t> buf; int ch; while((ch=fgetc(f))!=EOF) buf.push_back((int8_t)ch); fclose(f);
    int nc=buf.size()/N;
    vector<double> c1s;
    { string g=gets("c1s","0"); size_t p0=0; while(true){ size_t p1=g.find(',',p0); c1s.push_back(atof(g.substr(p0,p1==string::npos?string::npos:p1-p0).c_str())); if(p1==string::npos) break; p0=p1+1; } }
    double m=atof(gets("m","0").c_str());
    struct Acc{ double sw=0,swe=0,sw2=0; };
    vector<Acc> acc(c1s.size());
    double baseE=0;
    auto fullratio=[&](St& c, int i, int j)->double{
      double rd=det_ratio_exchange(c,i,j,false);
      double rj=exp(deltaJ(c,i,j));
      double ms=marshall_flip_odd(i,j)? -1.0:1.0;
      return ms*fabs(rd)*rj;
    };
    for(int k=0;k<nc;k++){
      vector<int8_t> s(buf.begin()+(size_t)k*N, buf.begin()+(size_t)(k+1)*N);
      St c; c.init(s);
      double diag=diag_energy(c.s);
      vector<int> fb; vector<double> rb;
      double E0=diag;
      for(size_t b=0;b<bonds.size();b++){
        int i=bonds[b].first, j=bonds[b].second;
        if(c.s[i]==c.s[j]) continue;
        double r=fullratio(c,i,j);
        E0 += 0.5*r; fb.push_back((int)b); rb.push_back(r);
      }
      vector<double> Ez(fb.size());
      for(size_t t=0;t<fb.size();t++){
        int i=bonds[fb[t]].first, j=bonds[fb[t]].second;
        // move to neighbor z
        det_ratio_exchange(c,i,j,true);
        double Ez_=diag_energy(c.s);
        for(size_t u=0;u<bonds.size();u++){
          int p=bonds[u].first, q=bonds[u].second;
          if(c.s[p]==c.s[q]) continue;
          double rz=fullratio(c,p,q);
          Ez_ += 0.5*rz;
        }
        Ez[t]=Ez_;
        // return to original
        det_ratio_exchange(c,i,j,true);
        c.build();
      }
      baseE += E0;
      for(size_t a=0;a<c1s.size();a++){
        double g=1.0 + c1s[a]*(E0-m);
        double Ed=diag;
        for(size_t t=0;t<fb.size();t++){
          double gz=1.0 + c1s[a]*(Ez[t]-m);
          Ed += 0.5*rb[t]*gz/g;
        }
        double wt=g*g;
        acc[a].sw += wt; acc[a].swe += wt*Ed; acc[a].sw2 += wt*wt;
      }
      if(k%4==0){ fprintf(stderr,"cfg %d/%d E0/site %.6f\n", k, nc, E0/N); }
    }
    printf("base mean per site %.8f configs %d\n", baseE/nc/N, nc);
    for(size_t a=0;a<c1s.size();a++){
      double ess=acc[a].sw*acc[a].sw/acc[a].sw2;
      printf("c1 %.6g E/site %.8f ess %.1f\n", c1s[a], acc[a].swe/acc[a].sw/N, ess);
    }
    return 0;
  }
  fprintf(stderr,"unknown mode\n"); return 1;
}
