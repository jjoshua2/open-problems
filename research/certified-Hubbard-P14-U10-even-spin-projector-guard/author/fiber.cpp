#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using Z=mpz_class;using I=__int128_t;using UI=__uint128_t;
constexpr int n=1001,FULL=n*n;
vector<int> masks;int ranki[1<<14];
array<vector<pair<int,int>>,n> adj;
array<array<int,14>,n> rot,gaugeSign;
vector<int64_t> q(FULL),X(FULL);
vector<int> perm,inv;vector<vector<int>> later;
int pos(int spin,int a,int b){return spin==0?a*n+b:b*n+a;}
Z cv(UI n){Z z;uint64_t w[2]={uint64_t(n),uint64_t(n>>64)};mpz_import(z.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,w);return z;}
string str128(I n){if(n>=0)return cv(UI(n)).get_str();Z z=-cv(UI(-n));return z.get_str();}
I cvi(const Z&x){assert(mpz_sizeinbase(x.get_mpz_t(),2)<=126);Z z=abs(x);uint64_t w[2]={0,0};size_t c;mpz_export(w,&c,-1,sizeof(uint64_t),0,0,z.get_mpz_t());assert(c<=2);UI a=UI(w[0])|(UI(w[1])<<64);return x<0?-I(a):I(a);}
I abs128(I x){return x<0?-x:x;}
void read64(string fn,vector<int64_t>&a){ifstream f(fn,ios::binary);assert(f);f.read((char*)a.data(),a.size()*8);assert(f.gcount()==(long)a.size()*8);char c;assert(!f.get(c));}
void write64(ofstream&f,int64_t x){uint64_t u=x;uint8_t b[8];for(int k=0;k<8;k++)b[k]=u>>(8*k);f.write((char*)b,8);}
double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
int lookup(int a,int b){for(auto[e,s]:adj[a])if(e==b)return s;return 0;}
int main(int argc,char**argv){assert(argc==2);string mode=argv[1];assert(mode=="prep"||mode=="factor");
 double deadline=stod(getenv("DEADLINE_MONOTONIC"));
 fill(ranki,ranki+(1<<14),-1);
 for(int m=0;m<(1<<14);m++)if(__builtin_popcount((unsigned)m)==4){ranki[m]=masks.size();masks.push_back(m);}
 assert(masks.size()==n);int edges=0,seam_one=0;
 for(int a=0;a<n;a++){
  int m=masks[a];
  for(int p=0;p<14;p++){
   int b=(p+1)%14;int x=(m>>p)&1,y=(m>>b)&1;if(x==y)continue;
   int from=x?p:b,to=x?b:p,z=m^(1<<from)^(1<<to),v=ranki[z];assert(v>=0);
   int s=(__builtin_popcount(unsigned(m&((1<<from)-1)))+__builtin_popcount(unsigned((m^(1<<from))&((1<<to)-1))))%2?1:-1;
   assert(s==(p==13?1:-1));adj[a].push_back({v,s});edges++;seam_one+=s==1;
  }
  assert(adj[a].size()<=8);sort(adj[a].begin(),adj[a].end());for(int k=1;k<(int)adj[a].size();k++)assert(adj[a][k-1].first!=adj[a][k].first);
  for(int g=0;g<14;g++){
   vector<int> b;int m2=0;for(int k=0;k<14;k++)if(m>>k&1){int x=(k+g)%14;b.push_back(x);m2|=1<<x;}
   int invs=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)invs+=b[i]>b[j];rot[a][g]=ranki[m2];gaugeSign[a][g]=invs%2?-1:1;assert(rot[a][g]>=0);
  }
 }
 assert(edges==6160&&seam_one==440);
 long long cov=0;
 for(int a=0;a<n;a++)for(auto[b,s]:adj[a]){
  assert(lookup(b,a)==s);
  for(int g=0;g<14;g++){assert(lookup(rot[a][g],rot[b][g])==s*gaugeSign[a][g]*gaugeSign[b][g]);cov++;}
 }
 vector<int> reps;array<int,n> shift{},canonical{};int shorto=0,longo=0;
 for(int a=0;a<n;a++){
  int m=a,g0=0;set<int> orb;
  for(int g=0;g<14;g++){orb.insert(rot[a][g]);if(rot[a][g]<m){m=rot[a][g];g0=g;}}
  canonical[a]=m;shift[a]=g0;
  assert(orb.size()==7||orb.size()==14);
  if(m==a){reps.push_back(a);shorto+=orb.size()==7;longo+=orb.size()==14;}
 }
 assert(reps.size()==73&&shorto==3&&longo==70);
 read64("q-full.i64",q);read64("X-full.i64",X);
 auto [mn,mx]=minmax_element(q.begin(),q.end());assert(*mn>0&&*mx==(1LL<<50));
 long long physicalhops=0,physicalseams=0,maps=0;
 for(int a=0;a<n;a++)for(int b=0;b<n;b++){
  int i=a*n+b;I x=I(10*__builtin_popcount(unsigned(masks[a]&masks[b])))*q[i];
  for(auto [j,s]:adj[a]){x-=q[j*n+b];physicalhops++;physicalseams+=s==1;}
  for(auto [j,s]:adj[b]){x-=q[a*n+j];physicalhops++;physicalseams+=s==1;}
  assert(x==X[i]&&Z((long)X[i])*3015223>=Z(-30319576)*Z((long)q[i]));
  assert(q[i]==q[pos(0,rot[a][shift[b]],canonical[b])]);maps++;
  assert(q[i]==q[pos(1,rot[b][shift[a]],canonical[a])]);maps++;
 }
 assert(physicalhops==12332320&&physicalseams==880880&&maps==2004002);
 ofstream controls(mode=="prep"?"controls-new.txt":"controls-replay.txt");controls<<"single_spin_edges "<<edges<<" single_spin_seam "<<seam_one<<" signed_covariance "<<cov<<" spectator_reps "<<reps.size()<<" short "<<shorto<<" long "<<longo<<" all_translation_q "<<maps<<" physical_hops "<<physicalhops<<" physical_seams "<<physicalseams<<"\n";
 // Greedy symbolic minimum-degree fill, numeric order never used.
 vector<set<int>> graph(n);vector<bool> live(n,true);for(int i=0;i<n;i++)for(auto[j,s]:adj[i])graph[i].insert(j);
 vector<vector<int>> origLater;long long updates=0,nnz=0;
 for(int k=0;k<n;k++){
  int p=-1;for(int a=0;a<n;a++)if(live[a]&&(p<0||graph[a].size()<graph[p].size()))p=a;
  assert(p>=0);vector<int> N(graph[p].begin(),graph[p].end());perm.push_back(p);origLater.push_back(N);
  updates+=(long long)N.size()*(N.size()+1)/2;nnz+=N.size()+1;
  for(int a:N){assert(live[a]&&graph[a].erase(p)==1);for(int b:N)if(a!=b)graph[a].insert(b);}
  graph[p].clear();live[p]=false;
 }
 ofstream sym(mode=="prep"?"symbolic-new.tsv":"symbolic-replay.tsv");sym<<"updates "<<updates<<" nnz "<<nnz<<"\n";
 assert(updates<=50000000&&nnz<=501501);
 inv.resize(n);later.resize(n);for(int k=0;k<n;k++)inv[perm[k]]=k;
 for(int k=0;k<n;k++){
  for(int j:origLater[k]){assert(inv[j]>k);later[k].push_back(inv[j]);}
  sort(later[k].begin(),later[k].end());sym<<k<<'	'<<perm[k];for(int j:later[k])sym<<'	'<<j;sym<<'\n';
 }
 sym.close();controls.close();cout<<"full source/q/CAR/gauge controls passed; symbolic updates "<<updates<<" nnz "<<nnz<<endl;
 if(mode=="prep"){
  ofstream edgesfile("adj.tsv");for(int a=0;a<n;a++)for(auto[b,s]:adj[a])edgesfile<<a<<'\t'<<b<<'\t'<<s<<'\n';
  ofstream diags("fiber-diags.tsv");
  for(int spin=0;spin<2;spin++)for(int spectator:reps)for(int a=0;a<n;a++){
   int64_t sum=0;for(auto[b,s]:adj[a])sum+=q[pos(spin,b,spectator)];int64_t qa=q[pos(spin,a,spectator)];assert(I(sum)<I(51)*qa);
   diags<<spin<<'\t'<<spectator<<'\t'<<a<<'\t'<<sum<<'\t'<<qa<<'\n';
  }
  ofstream rs("spectator-map.tsv");
  for(int a=0;a<n;a++)rs<<a<<'\t'<<masks[a]<<'\t'<<canonical[a]<<'\t'<<shift[a]<<'\n';
  return 0;
 }
 // Exact prior base decomposition, UP only; spin symmetry independently checked by symmetry.py.
 const long T=1048576;Z D,nstar;ifstream lower("current-lower.tsv");lower>>nstar>>D;assert(lower&&D>0);int te;assert(!(lower>>te));
 array<array<long,n>,2> dp{};
 ifstream dt("parent-ticks.tsv");for(int spin=0;spin<2;spin++)for(int b:reps){int x,y;long p;dt>>x>>y>>p;assert(dt&&x==spin&&y==b&&p>0);dp[spin][b]=p;}
 assert(!(dt>>te));
 vector<double> mid(73073);ifstream fm("midpoints.f64le",ios::binary);assert(fm);fm.read((char*)mid.data(),mid.size()*8);assert(fm.gcount()==long(mid.size()*8));char byte;assert(!fm.get(byte));
 ifstream md("base-diags.tsv");for(int spin=0;spin<2;spin++)for(int b:reps)for(int a=0;a<n;a++){int x,y,z;Z num,den;md>>x>>y>>z>>num>>den;assert(md&&x==spin&&y==b&&z==a);long qa=q[pos(spin,a,b)],sx=X[pos(spin,a,b)],S=0;for(auto[j,s]:adj[a])S+=q[pos(spin,j,b)];Z qz(qa);assert(num==T*D*(2*Z(S)+Z(sx))+D*qz*(dp[spin^1][canonical[a]]-dp[spin][b])-T*qz*nstar&&den==2*T*D*qz);}
 assert(!(md>>te));
 // Read the complete pre-frozen exact dyadic proposal set. p=-1 means baseline-only.
 ifstream targets("target-p.tsv");vector<long> ps;
 for(int spectator:reps){int s2,b2;long pp;targets>>s2>>b2>>pp;assert(targets&&s2==0&&b2==spectator&&pp>0);ps.push_back(pp);}
 int trash;assert(!(targets>>trash));
 int nstrong=73;
 ofstream pivots("pivot-signs.tsv");ofstream factors("factors-i64le.bin",ios::binary),rows("residual-rows.tsv"),receipts("fibers-new.tsv"),accepted("accepted.tsv");
 Z Q2=Z(1)<<80;I Q2i=I(1)<<80;
 vector<double> M(n*n);vector<int64_t> Zf(n*n);vector<I> C(n*n),rad(n);
 int attempted=0,passcount=0,label=0;long long totalrows=0;I minall=0;
 for(int spectator:reps){
  int spin=0;long p=ps[label++];
  double delta=double(p)/1048576.;assert(isfinite(delta));attempted++;
  double st=now();fill(M.begin(),M.end(),0);fill(Zf.begin(),Zf.end(),0);fill(C.begin(),C.end(),0);fill(rad.begin(),rad.end(),0);
  vector<int64_t> sums(n),qs(n);
  for(int i=0;i<n;i++){
   int a=perm[i];qs[i]=q[pos(spin,a,spectator)];int64_t S=0;
   for(auto[b,s]:adj[a]){S+=q[pos(spin,b,spectator)];M[i*n+inv[b]]=s;}
   sums[i]=S;assert(I(S)<I(51)*qs[i]);M[i*n+i]=mid[(label-1)*n+a]-delta-ldexp(1.,-20);assert(isfinite(M[i*n+i]));
  }
  double minpivot=INFINITY;bool factorpass=true;int fail=-1,neg=0;double failvalue=0;vector<int> signs(n,0);
  for(int k=0;k<n;k++){
   double pivot=M[k*n+k];minpivot=min(minpivot,pivot);
   if(!isfinite(pivot)||pivot==0){factorpass=false;fail=k;failvalue=pivot;break;}
   int sg=pivot<0?-1:1;signs[k]=sg;neg+=sg<0;if(neg>1){factorpass=false;fail=k;failvalue=pivot;break;}
   double root=sqrt(abs(pivot));double zz=ldexp(root,40);
   if(!isfinite(zz)){factorpass=false;fail=k;failvalue=zz;break;}assert(abs(zz)<double(1LL<<44));Zf[k*n+k]=llround(zz);
   for(int i:later[k]){
    double x=sg*M[i*n+k]/root;M[i*n+k]=x;double val=ldexp(x,40);
    if(!isfinite(val)){factorpass=false;fail=k;failvalue=val;break;}assert(abs(val)<double(1LL<<44));Zf[i*n+k]=llround(val);
   }
   if(!factorpass)break;
   auto& ns=later[k];for(size_t a=0;a<ns.size();a++){int i=ns[a];double li=M[i*n+k];for(size_t b=0;b<=a;b++){int j=ns[b];M[i*n+j]-=sg*li*M[j*n+k];}}
  }
  for(int k=0;k<n;k++){pivots<<spectator<<'\t'<<k<<'\t'<<signs[k]<<'\n';write64(factors,Zf[k*n+k]);for(int i:later[k])write64(factors,Zf[i*n+k]);}factors.flush();
  bool pass=false;I minimum=0;int minrow=-1;
  if(!factorpass){
   receipts<<spin<<'\t'<<spectator<<'\t'<<p<<"\tFACTOR_NONWIN\t"<<fail<<'\t'<<setprecision(17)<<failvalue<<'\t'<<now()-st<<"\n";
   accepted<<spin<<'\t'<<spectator<<"\t0\t1048576\tFACTOR_NONWIN\n";
  }else{
   for(int k=0;k<n;k++){
    vector<int> ns;ns.push_back(k);ns.insert(ns.end(),later[k].begin(),later[k].end());
    for(size_t a=0;a<ns.size();a++){int i=ns[a];I li=Zf[i*n+k];assert(abs128(li)<(I(1)<<44));for(size_t b=0;b<=a;b++){int j=ns[b];I v=li*I(Zf[j*n+k])*signs[k];C[i*n+j]+=v;}}
   }
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    I val=I(lookup(perm[i],perm[j]))*Q2i-C[i*n+j];assert(abs128(C[i*n+j])<(I(1)<<98));rad[i]+=abs128(val);rad[j]+=abs128(val);
   }
   pass=true;
   for(int i=0;i<n;i++){
    int a=perm[i];Z qz((long)qs[i]),sz((long)sums[i]),xz((long)X[pos(spin,a,spectator)]);
    Z num=(T*D*(2*sz+xz)+D*qz*(dp[spin^1][canonical[a]]-dp[spin][spectator]-2*p)-T*qz*nstar)*Q2,den=2*T*D*qz,fl;
    mpz_fdiv_q(fl.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());assert(fl*den<=num&&(fl+1)*den>num);
    I diagonal=cvi(fl)-C[i*n+i],margin=diagonal-rad[i];assert(abs128(C[i*n+i])<(I(1)<<98)&&rad[i]<(I(1)<<109));
    if(i==0||margin<minimum){minimum=margin;minrow=i;}pass&=margin>0;
    rows<<spin<<'\t'<<spectator<<'\t'<<i<<'\t'<<str128(diagonal)<<'\t'<<str128(rad[i])<<'\t'<<str128(margin)<<'\n';totalrows++;
   }
   rows.flush();receipts<<spin<<'\t'<<spectator<<'\t'<<p<<'\t'<<(pass?"PASS":"RESIDUAL_NONWIN")<<'\t'<<minrow<<'\t'<<str128(minimum)<<'\t'<<setprecision(17)<<minpivot<<'\t'<<neg<<'\t'<<now()-st<<'\n';
   if(pass){
    passcount++;if(passcount==1)minall=minimum;else minall=min(minall,minimum);accepted<<spin<<'\t'<<spectator<<'\t'<<p<<"\t1048576\tPASS\n";
   }else accepted<<spin<<'\t'<<spectator<<"\t0\t1048576\tRESIDUAL_NONWIN\n";
  }
  receipts.flush();accepted.flush();if(!pass){cout<<"final label failed; no aggregate"<<endl;return 6;}double dt=now()-st;
  if(attempted==1){double first=dt;double forecast=2*first*nstrong+120;cout<<"first fixed factor time "<<first<<" forecast "<<forecast<<" remaining "<<deadline-now()<<endl;if(!(forecast<deadline-now()))return 5;}
  if(attempted%10==0)cout<<"attempts "<<attempted<<" passing "<<passcount<<endl;
  if(!(now()<deadline))return 5;
 }
 assert(label==73&&attempted==nstrong);ofstream result("factor-complete.txt");result<<label<<'\t'<<attempted<<'\t'<<passcount<<'\t'<<totalrows<<'\t'<<str128(minall)<<'\n';cout<<"complete labels "<<label<<" attempted "<<attempted<<" PASS "<<passcount<<endl;
}
