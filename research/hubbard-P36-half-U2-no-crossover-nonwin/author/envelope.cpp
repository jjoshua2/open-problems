#include <bits/stdc++.h>
#include <sys/resource.h>
#include <omp.h>
using namespace std;using I128=__int128_t;
using Sig=vector<pair<int,int>>;
struct Motif{array<int,4> e;vector<pair<uint64_t,uint64_t>> tuples;vector<int> lev,rad,stride,mask;vector<uint16_t> envelope;int sig;};
const int HROWS=54964,NENERGY=57,NAUX=7285,NVAR=NENERGY+NAUX+1,GAMMA=NVAR-1;
int orbE[36],orbX[36],orbY[36],deg[9]={1,4,4,4,10,4,4,4,1};
vector<Motif> mot;vector<Sig>sigs;
vector<array<int,9>>hs;
auto start=chrono::steady_clock::now();
double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
void req(bool a,const char*s){if(!a)throw runtime_error(s);}
int eneidx(int E){req(E>=-28&&E<=28,"energy support");return E+28;}
int pop(uint32_t x){return __builtin_popcount(x);}
string dec(I128 x){if(!x)return"0";bool n=x<0;if(n)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(n)s+='-';reverse(s.begin(),s.end());return s;}
Sig sigof(array<int,4> e){
 auto [x,y,u,v]=e;map<int,int> z;z[u-x]++;z[v-y]++;z[v-x]--;z[u-y]--;
 Sig s;for(auto [a,b]:z)if(b)s.emplace_back(a,b);req(!s.empty(),"nonzero signature");
 if(s[0].second<0)for(auto &v:s)v.second=-v.second;
 return s;
}
void histrec(int at,int left,array<int,9>&h){if(at==9){if(left==0)hs.push_back(h);return;}for(int x=0;x<=min(deg[at],left);x++){h[at]=x;histrec(at+1,left-x,h);}}
void makeMotifs(){
 int z[]={2,1,-1,-2,-1,1};int cnt[9]={};
 for(int x=0;x<6;x++)for(int y=0;y<6;y++){int i=x*6+y;orbX[i]=x;orbY[i]=y;orbE[i]=-z[x]-z[y];cnt[orbE[i]+4]++;}
 for(int i=0;i<9;i++)req(cnt[i]==deg[i],"orbit shell degeneracy");
 vector<pair<int,int>>pairs[36];
 for(int a=0;a<36;a++)for(int b=a+1;b<36;b++)pairs[((orbX[a]+orbX[b])%6)*6+(orbY[a]+orbY[b])%6].emplace_back(a,b);
 map<array<int,4>,vector<pair<uint64_t,uint64_t>>>m;
 for(auto &pp:pairs)for(auto [a,b]:pp)for(auto [c,d]:pp){
  if(a==c||a==d||b==c||b==d)continue;
  int x=min(orbE[a],orbE[b]),y=max(orbE[a],orbE[b]),u=min(orbE[c],orbE[d]),v=max(orbE[c],orbE[d]);
  if(x==y||u==v)continue;
  m[{x,y,u,v}].push_back({(1ULL<<a)|(1ULL<<b),(1ULL<<c)|(1ULL<<d)});
 }
 uint64_t tuples=0,assign=0,updates=0;set<Sig>sigset;
 for(auto &[e,t]:m){
  Motif f{};f.e=e;f.tuples=t;tuples+=t.size();
  set<int> lev(e.begin(),e.end());f.lev.assign(lev.begin(),lev.end());
  int stride=1;for(int j:f.lev){f.stride.push_back(stride);f.rad.push_back(deg[j+4]+1);stride*=deg[j+4]+1;}
  f.envelope.resize(stride);f.mask.resize(f.lev.size());int n=0;
  for(int k=0;k<(int)f.lev.size();k++){int j=f.lev[k];for(int a=0;a<36;a++)if(orbE[a]==j)f.mask[k]|=1U<<n++;}
  req(n<=22,"local bit count");assign+=(1ULL<<n);updates+=(uint64_t)t.size()*(1ULL<<(n-4));sigset.insert(sigof(e));mot.push_back(move(f));
 }
 sigs.assign(sigset.begin(),sigset.end());for(auto &m:mot)m.sig=lower_bound(sigs.begin(),sigs.end(),sigof(m.e))-sigs.begin();
 req(mot.size()==429&&tuples==8304&&assign==365217536&&updates==758083776&&sigs.size()==149,"motif census");
 array<int,9>h{};histrec(0,18,h);req(hs.size()==HROWS,"histogram census");
 cout<<"motifs "<<mot.size()<<" tuples "<<tuples<<" local assignments "<<assign<<" subset increments "<<updates<<" signatures "<<sigs.size()<<" histograms "<<hs.size()<<endl;
}
int hindex(const Motif&m,const array<int,9>&h){int k=0;for(int i=0;i<(int)m.lev.size();i++)k+=h[m.lev[i]+4]*m.stride[i];return k;}
void calculateEnvelope(){
 uint64_t assignments=0,updates=0;
 // Independent complete local masks per motif. Each motif isolated, fixed static scheduling.
 #pragma omp parallel for schedule(static) reduction(+:assignments,updates)
 for(int j=0;j<(int)mot.size();j++){
  auto&m=mot[j];array<int,36> ix;ix.fill(-1);int n=0;
  for(int e:m.lev)for(int a=0;a<36;a++)if(orbE[a]==e)ix[a]=n++;
  uint32_t all=(1U<<n)-1;
  vector<uint16_t> count(1U<<n);
  for(auto [rr,aa]:m.tuples){
   uint32_t r=0,a=0;for(int i=0;i<36;i++){if(rr>>i&1){req(ix[i]>=0,"removed local");r|=1U<<ix[i];}if(aa>>i&1){req(ix[i]>=0,"added local");a|=1U<<ix[i];}}
   req(pop(r)==2&&pop(a)==2&&!(r&a),"tuple bits");
   uint32_t free=all^(r|a);
   for(uint32_t s=free;;s=(s-1)&free){count[r|s]++;updates++;if(!s)break;}
  }
  for(uint32_t mask=0;mask<=all;mask++){
   int k=0;for(int i=0;i<(int)m.lev.size();i++)k+=pop(mask&m.mask[i])*m.stride[i];
   req(k<(int)m.envelope.size(),"local hist");
   m.envelope[k]=max(m.envelope[k],count[mask]);assignments++;
  }
  for(auto v:m.envelope)req(v<=m.tuples.size(),"max envelope");
 }
 req(assignments==365217536&&updates==758083776,"complete envelope");
 cout<<"ENVELOPE full scans "<<assignments<<" increments "<<updates<<" elapsed "<<elapsed()<<endl;
}
void writeEnvelope(){
 ofstream f("envelope.tsv");
 for(auto&m:mot){f<<m.e[0]<<'\t'<<m.e[1]<<'\t'<<m.e[2]<<'\t'<<m.e[3]<<'\t'<<m.tuples.size()<<'\t'<<m.sig<<'\t'<<m.envelope.size();for(auto v:m.envelope)f<<'\t'<<v;f<<'\n';}
 req(bool(f),"envelope save");
 ofstream g("histograms.tsv");for(auto &h:hs){int E=0;for(int j=0;j<9;j++)E+=(j-4)*h[j];g<<E;for(auto n:h)g<<'\t'<<n;g<<'\n';}
 req(bool(g),"histograms");
}
void readEnvelope(){
 ifstream f("envelope.tsv");req(bool(f),"envelope input");
 for(auto&m:mot){
  array<int,4>e;int n,s,k;f>>e[0]>>e[1]>>e[2]>>e[3]>>n>>s>>k;
  req(bool(f)&&e==m.e&&n==(int)m.tuples.size()&&s==m.sig&&k==(int)m.envelope.size(),"envelope metadata");
  for(auto &v:m.envelope){int x;f>>x;req(bool(f)&&x>=0&&x<=n,"envelope max guard");v=x;}
 }
 int x;req(!(f>>x),"envelope EOF");
}
template<class T>void binwrite(const char*name,const vector<T>&v){ofstream f(name,ios::binary);f.write((const char*)v.data(),v.size()*sizeof(T));req(bool(f),"matrix write");}
void matrix(){
 // Deterministic map to active (E,signature) aux variables, actual nonzero envelope counts.
 set<pair<int,int>>active;
 int mxrow=0;
 for(auto&h:hs){int E=0;for(int j=0;j<9;j++)E+=(j-4)*h[j];for(auto&m:mot)if(m.envelope[hindex(m,h)]>0)active.emplace(E,m.sig);}
 req(active.size()==NAUX,"aux complete");
 vector<pair<int,int>>keys(active.begin(),active.end());map<pair<int,int>,int>id;for(int i=0;i<NAUX;i++)id[keys[i]]=NENERGY+i;
 ofstream aux("aux-map.tsv");for(int k=0;k<NAUX;k++){auto [E,s]=keys[k];aux<<k+NENERGY<<'\t'<<E<<'\t'<<s;for(auto [d,c]:sigs[s])aux<<'\t'<<d<<':'<<c;aux<<'\n';}req(bool(aux),"aux save");
 vector<int32_t>ind,val,ptr;ind.reserve(6100000);val.reserve(6100000);ptr.reserve(HROWS+2*NAUX+1);ptr.push_back(0);
 vector<int> coef(NVAR);
 // inequality -180W+180gamma <=0. Use integer row coefficients, convert to double /180 in LP.
 for(auto&h:hs){
  fill(coef.begin(),coef.end(),0);int E=0;for(int j=0;j<9;j++)E+=(j-4)*h[j];
  coef[eneidx(E)]-=360*E+10764;
  for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(h[i]&&(deg[j]-h[j]))coef[eneidx(E+j-i)]+=10*h[i]*(deg[j]-h[j]);
  for(auto&m:mot){int v=m.envelope[hindex(m,h)];if(v)coef[id.at({E,m.sig})]+=10*v;}
  coef[GAMMA]=180;
  for(int i=0;i<NVAR;i++)if(coef[i]){ind.push_back(i);val.push_back(coef[i]);}
  ptr.push_back(ind.size());mxrow=max(mxrow,ptr.back()-ptr[ptr.size()-2]);
 }
 uint64_t hnnz=ind.size();
 // abs auxiliary constraints ±Σs*c_{E+Δ}−ζ<=0, scale by180.
 for(int k=0;k<NAUX;k++){auto[E,s]=keys[k];for(int sign:{-1,1}){
  vector<pair<int,int>> t;for(auto[d,v]:sigs[s])t.emplace_back(eneidx(E+d),180*sign*v);t.emplace_back(NENERGY+k,-180);
  sort(t.begin(),t.end());for(auto[i,v]:t){ind.push_back(i);val.push_back(v);}ptr.push_back(ind.size());
 }}
 req(ptr.size()==HROWS+2*NAUX+1&&ind.size()==val.size()&&ind.size()<=6000000,"matrix finite size");
 binwrite("csr-ind.bin",ind);binwrite("csr-val.bin",val);binwrite("csr-ptr.bin",ptr);
 cout<<"MATRIX rows "<<ptr.size()-1<<" cols "<<NVAR<<" nnz "<<ind.size()<<" histogram_nnz "<<hnnz<<" max row "<<mxrow<<" elapsed "<<elapsed()<<endl;
}
void verify(){
 ifstream qf("q.txt");req(bool(qf),"q input");
 vector<int64_t>q(NENERGY);bool positive=true;
 for(int i=0;i<NENERGY;i++){qf>>q[i];req(bool(qf),"q entries");if(q[i]<(1LL<<10)||q[i]>(1LL<<60))positive=false;}
 int64_t tmp;req(!(qf>>tmp),"q EOF");
 if(q[0]!=(1LL<<40))positive=false;
 I128 mn=(I128)1<<120,mx=-mn;int mi=-1;uint64_t negative=0,zero=0,terms=0;
 for(int j=0;j<HROWS;j++){
  auto&h=hs[j];int E=0;for(int k=0;k<9;k++)E+=(k-4)*h[k];
  I128 w=(I128)(360*E+10764)*q[eneidx(E)];
  for(int a=0;a<9;a++)for(int b=0;b<9;b++)if(h[a]&&(deg[b]-h[b]))w-=(I128)10*h[a]*(deg[b]-h[b])*q[eneidx(E+b-a)];
  // independent of CSR: literal four-path expression per actual motif.
  for(auto&m:mot){int k=m.envelope[hindex(m,h)];if(!k)continue;auto[x,y,u,v]=m.e;
   I128 z=(I128)q[eneidx(E+u-x)]+q[eneidx(E+v-y)]-q[eneidx(E+v-x)]-q[eneidx(E+u-y)];
   if(z<0)z=-z;
   w-=(I128)10*k*z;terms++;
  }
  if(w<mn){mn=w;mi=j;}mx=max(mx,w);negative+=w<0;zero+=w==0;
 }
 cout<<"EXACT rows "<<HROWS<<" positive_bounds "<<positive<<" motif_terms "<<terms<<" min "<<dec(mn)<<" max "<<dec(mx)<<" negative "<<negative<<" zero "<<zero<<" argmin "<<mi<<" hist";
 for(auto n:hs[mi])cout<<" "<<n;
 cout<<" elapsed "<<elapsed()<<endl;
 bool pass=positive&&negative==0;
 cout<<(pass?"EXACT FULL PASS":"EXACT SCOPED NONWIN")<<endl;
}
int main(int argc,char**argv){
 try{req(argc==2,"mode");omp_set_num_threads(2);makeMotifs();string m=argv[1];
 if(m=="preflight"){
  // Fixed diagnostic first lexicographic motif, exact full max. No q/candidate.
  auto f=mot.front();cout<<"first motif "<<f.e[0]<<" "<<f.e[1]<<" "<<f.e[2]<<" "<<f.e[3]<<" tuples "<<f.tuples.size()<<" levels "<<f.lev.size()<<" elapsed "<<elapsed()<<endl;
 }else if(m=="build"){calculateEnvelope();writeEnvelope();matrix();}else if(m=="exact"){readEnvelope();verify();}else throw runtime_error("mode");
 return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}
}
