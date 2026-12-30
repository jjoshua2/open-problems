#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <sstream>
#include <vector>
#include <sys/resource.h>
#include <omp.h>
using namespace std;
auto start=chrono::steady_clock::now();
double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
long rss(){rusage r;getrusage(RUSAGE_SELF,&r);return r.ru_maxrss;}
void ck(bool b,const char*s){if(!b){cerr<<"FAIL "<<s<<" elapsed "<<elapsed()<<" rss "<<rss()<<"\n";exit(1);}}
using I128=__int128_t;
string dec(I128 x){if(!x)return "0";bool n=x<0;if(n)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(n)s+='-';reverse(s.begin(),s.end());return s;}
int pop(uint32_t x){return __builtin_popcount(x);}
using Key=array<int,4>;using Sig=vector<pair<int,int>>;using Hist=array<int,9>;
struct Orb{int x,y,e;};struct Pair{int a,b,x,y;};
struct Mot{Key k; vector<pair<uint64_t,uint64_t>> pairs; vector<int> shell; vector<int> stride; vector<int> tab; int sig;};
const int deg[9]={1,4,4,4,10,4,4,4,1};
Sig signature(Key x){
 map<int,int> q;
 q[x[2]-x[0]]++;q[x[3]-x[1]]++;q[x[3]-x[0]]--;q[x[2]-x[1]]--;
 Sig s;for(auto [d,n]:q)if(n)s.emplace_back(d,n);
 ck(!s.empty(),"sig");if(s[0].second<0)for(auto &p:s)p.second=-p.second;return s;
}
int idx(const Mot&m,const Hist&h){int z=0;for(int i=0;i<(int)m.shell.size();i++)z+=m.stride[i]*h[m.shell[i]+4];return z;}
int E(const Hist&h){int r=0;for(int j=0;j<9;j++)r+=(j-4)*h[j];return r;}
template<class T> vector<T> readbin(const string&path){ifstream f(path,ios::binary|ios::ate);ck(bool(f),"file");auto n=f.tellg();ck(n>=0&&n%(int)sizeof(T)==0,"bin size");vector<T>x(n/sizeof(T));f.seekg(0);f.read((char*)x.data(),n);ck(bool(f)&&f.peek()==EOF,"bin read");return x;}
int main(){
 const string base="/tmp/p36_cone_kelley/";
 // Alternate orbital order y-major (physical momentum indices, not author's x-major).
 vector<Orb> orb;array<int,9> sh{};
 int eps[]={-2,-1,1,2,1,-1};
 for(int y=0;y<6;y++)for(int x=0;x<6;x++){orb.push_back({x,y,eps[x]+eps[y]});sh.back()+=0;sh[eps[x]+eps[y]+4]++;}
 for(int k=0;k<9;k++)ck(sh[k]==deg[k],"shell count");
 vector<Pair> pairlist;for(int a=0;a<36;a++)for(int b=a+1;b<36;b++)pairlist.push_back({a,b,(orb[a].x+orb[b].x)%6,(orb[a].y+orb[b].y)%6});
 map<Key,vector<pair<uint64_t,uint64_t>>> dict;
 for(auto a:pairlist)for(auto b:pairlist){
  if(a.x!=b.x||a.y!=b.y||a.a==b.a||a.b==b.a||a.a==b.b||a.b==b.b)continue;
  int x=orb[a.a].e,y=orb[a.b].e,u=orb[b.a].e,v=orb[b.b].e;
  if(x==y||u==v)continue;
  if(y<x)swap(x,y);if(v<u)swap(u,v);
  dict[{x,y,u,v}].push_back({(1ULL<<a.a)|(1ULL<<a.b),(1ULL<<b.a)|(1ULL<<b.b)});
 }
 vector<Mot> motifs;set<Sig> ss;uint64_t tuples=0,local=0,checks=0,subset=0;
 for(auto &[k,p]:dict){
  set<int> lev(k.begin(),k.end());Mot m;m.k=k;m.pairs=p;m.shell.assign(lev.begin(),lev.end());
  int d=1,n=0;for(int e:m.shell){m.stride.push_back(d);d*=deg[e+4]+1;n+=deg[e+4];}
  m.tab.resize(d);
  tuples+=p.size();local+=(1ULL<<n);checks+=(1ULL<<n)*p.size();subset+=(1ULL<<(n-4))*p.size();
  ss.insert(signature(k));motifs.push_back(move(m));
 }
 vector<Sig>sigs(ss.begin(),ss.end());
 ck(motifs.size()==429&&tuples==8304&&local==365217536&&subset==758083776&&sigs.size()==149,"census");
 cout<<"MOTIFS "<<motifs.size()<<" tuples "<<tuples<<" masks "<<local<<" direct tests "<<checks<<" implied author subset increments "<<subset<<" sigs "<<sigs.size()<<endl;
 ifstream et(base+"envelope.tsv");ck(bool(et),"envelope");
 for(auto&m:motifs){Key k;int nt,sg,n;et>>k[0]>>k[1]>>k[2]>>k[3]>>nt>>sg>>n;
  m.sig=lower_bound(sigs.begin(),sigs.end(),signature(m.k))-sigs.begin();ck(bool(et)&&k==m.k&&nt==(int)m.pairs.size()&&sg==m.sig&&n==(int)m.tab.size(),"envelope metadata");
  for(int &x:m.tab){et>>x;ck(bool(et)&&x>=0&&x<=nt,"table value");}
 }
 int junk;ck(!(et>>junk),"envelope EOF");
 // Exact independent brute direct membership on EVERY local assignment;
 // no free-subset increments/count array. Two CPU static tasks and ≤22 bits.
 uint64_t actual=0,tests=0,cells=0;
 #pragma omp parallel for num_threads(2) schedule(dynamic,1) reduction(+:actual,tests,cells)
 for(int t=0;t<(int)motifs.size();t++){
  auto&m=motifs[t];vector<int> atoms;vector<uint32_t> hm;
  for(int e:m.shell){uint32_t z=0;for(int a=0;a<36;a++)if(orb[a].e==e){z|=(1U<<atoms.size());atoms.push_back(a);}hm.push_back(z);}
  int n=atoms.size();ck(n<=22,"local dimension");
  vector<uint32_t> need,unionmask;
  for(auto [r,a]:m.pairs){uint32_t p=0,q=0;for(int k=0;k<n;k++){if((r>>atoms[k])&1)p|=1U<<k;if((a>>atoms[k])&1)q|=1U<<k;}ck(pop(p)==2&&pop(q)==2&&!(p&q),"local tuple");need.push_back(p);unionmask.push_back(p|q);}
  vector<int> alt(m.tab.size());
  for(uint32_t mask=0;mask<(1U<<n);mask++){
   int count=0;
   // Each physical tuple active iff two required removals occupied and added orbitals vacant.
   #pragma omp simd reduction(+:count)
   for(int k=0;k<(int)need.size();k++)count+=((mask&unionmask[k])==need[k]);
   int h=0;for(int k=0;k<(int)hm.size();k++)h+=pop(mask&hm[k])*m.stride[k];
   alt[h]=max(alt[h],count);
  }
  ck(alt==m.tab,"direct maximum differs");actual+=1ULL<<n;tests+=(1ULL<<n)*need.size();cells+=alt.size();
 }
 ck(actual==local&&tests==checks,"direct tests count");
 cout<<"ALL_LOCAL_MAXIMA_EXACT "<<actual<<" tests "<<tests<<" cells "<<cells<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 // Complete histogram enumeration via mixed radix Cartesian iteration, then sorted lexicographically.
 vector<Hist> hist;int combinations=1;for(int n:deg)combinations*=n+1;
 for(int x=0;x<combinations;x++){Hist h{};int u=x,sum=0;for(int j=0;j<9;j++){h[j]=u%(deg[j]+1);u/=deg[j]+1;sum+=h[j];}if(sum==18)hist.push_back(h);}
 sort(hist.begin(),hist.end());ck(hist.size()==54964,"full hist");
 ifstream hf(base+"histograms.tsv");for(auto&h:hist){int e;Hist t;hf>>e;for(int&v:t)hf>>v;ck(bool(hf)&&t==h&&e==E(h),"hist file");}ck(!(hf>>junk),"hist EOF");
 set<pair<int,int>> active;
 for(auto&h:hist)for(auto&m:motifs)if(m.tab[idx(m,h)])active.insert({E(h),m.sig});
 ck(active.size()==7285,"active aux exact");
 vector<pair<int,int>>aux(active.begin(),active.end());map<pair<int,int>,int> id;
 ifstream af(base+"aux-map.tsv");
 string line;for(int j=0;j<(int)aux.size();j++){getline(af,line);istringstream in(line);int i,e,s;in>>i>>e>>s;ck(bool(in)&&i==57+j&&make_pair(e,s)==aux[j],"aux exact metadata");
  for(auto [delta,v]:sigs[s]){string tok;in>>tok;ck(tok==to_string(delta)+":"+to_string(v),"aux signature");}string extra;ck(!(in>>extra),"aux extra");id[aux[j]]=i;
 }
 ck(!getline(af,line),"aux EOF");
 auto ind=readbin<int32_t>(base+"csr-ind.bin");auto val=readbin<int32_t>(base+"csr-val.bin");auto ptr=readbin<int32_t>(base+"csr-ptr.bin");
 ck(ind.size()==5995992&&val.size()==ind.size()&&ptr.size()==69535&&ptr.front()==0&&ptr.back()==(int)ind.size(),"CSR shapes");
 int r=0;uint64_t nnz=0;int maxrow=0;
 auto eq=[&](map<int,int>& c){int at=ptr[r];for(auto [i,x]:c)if(x){ck(i>=0&&i<7343&&at<ptr[r+1]&&ind[at]==i&&val[at]==x,"CSR row differs");at++;}ck(at==ptr[r+1],"CSR row length");nnz+=at-ptr[r];maxrow=max(maxrow,at-ptr[r]);r++;};
 for(auto&h:hist){
  int e=E(h);map<int,int> c;
  c[e+28]-=360*e+10764;
  for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(h[i]&&deg[j]>h[j]){int k=e+j-i;ck(k>=-28&&k<=28,"transfer support");c[k+28]+=10*h[i]*(deg[j]-h[j]);}
  for(auto&m:motifs){int v=m.tab[idx(m,h)];if(v)c[id.at({e,m.sig})]+=10*v;}
  c[7342]+=180;eq(c);
 }
 uint64_t hnnz=nnz;
 for(int i=0;i<(int)aux.size();i++)for(int sg:{-1,1}){
  auto [e,s]=aux[i];map<int,int> c;
  for(auto [d,v]:sigs[s]){ck(e+d>=-28&&e+d<=28,"signature support");c[e+d+28]+=180*sg*v;}
  c[57+i]-=180;eq(c);
 }
 ck(r==69534&&nnz==5995992&&hnnz==5928790&&maxrow==151,"all exact CSR");
 cout<<"FULL_CSR_MATCH rows "<<r<<" cols 7343 histogram_nnz "<<hnnz<<" nnz "<<nnz<<" maxrow "<<maxrow<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;

 // Independent exact Kelley chronology replay, no optimizer.
 using Cut=array<int64_t,57>;
 auto diag=[&](const Hist&h){Cut c{};int e=E(h);c[e+28]=360*e+10764;
  for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(h[i]&&deg[j]>h[j])c[e+j-i+28]-=10LL*h[i]*(deg[j]-h[j]);
  return c;
 };
 auto dot=[](const Cut&b,const Cut&q){I128 w=0;for(int i=0;i<57;i++)w+=I128(b[i])*q[i];return w;};
 auto readcut=[](istream&f){Cut b;for(auto&v:b){f>>v;ck(bool(f)&&v>-(1<<20)&&v<(1<<20),"cut coefficient bound");}return b;};
 vector<Cut> master;set<Cut> seen;array<int,57> first;first.fill(-1);
 for(int j=0;j<(int)hist.size();j++)if(first[E(hist[j])+28]<0)first[E(hist[j])+28]=j;
 ifstream ini(base+"initial.tsv");
 for(int i=0;i<57;i++){int e,h;string d;ini>>e>>h>>d;ck(bool(ini)&&e==i-28&&h==first[i]&&d=="DIAG","initial lex first");Cut b=readcut(ini);ck(b==diag(hist[h])&&seen.insert(b).second,"initial exact diag");master.push_back(b);}
 ck(!(ini>>junk),"initial EOF");
 for(int it=1;it<=18;it++){
  string pre=base+"iter"+(it<10?"0":"")+to_string(it);
  ifstream mf(pre+"-master.tsv");
  for(auto&b:master)ck(readcut(mf)==b,"master chronological vector");
  ck(!(mf>>junk),"master EOF");
  ifstream qf(pre+"-q.txt");Cut q;for(auto&v:q){qf>>v;ck(bool(qf)&&v>=(1LL<<10)&&v<=(1LL<<60),"q magnitude");}ck(!(qf>>junk)&&q[0]==(1LL<<40),"q normalization");
  array<vector<pair<I128,int>>,57> negatives;
  I128 mn=I128(1)<<120,mx=-mn;int im=-1;uint64_t neg=0,zeros=0,terms=0;
  ifstream rf(pre+"-rows.tsv");
  for(int h0=0;h0<(int)hist.size();h0++){
   const Hist&h=hist[h0];int e=E(h);I128 v=dot(diag(h),q);
   for(auto&m:motifs){
    int n=m.tab[idx(m,h)];if(!n)continue;
    auto k=m.k;I128 s=I128(q[e+k[2]-k[0]+28])+q[e+k[3]-k[1]+28]-q[e+k[3]-k[0]+28]-q[e+k[2]-k[1]+28];if(s<0)s=-s;
    v-=I128(10)*n*s;terms++;
   }
   int id1;string w;rf>>id1>>w;ck(bool(rf)&&id1==h0&&w==dec(v),"row exact replay");
   if(v<mn){mn=v;im=h0;}mx=max(mx,v);zeros+=v==0;
   if(v<0){neg++;negatives[e+28].push_back({v,h0});}
  }
  ck(!(rf>>junk)&&terms==8840930,"full row EOF and count");
  ifstream cf(pre+"-cuts.tsv");int added=0;int prior=master.size();
  for(int i=0;i<57;i++){
   auto&nn=negatives[i];sort(nn.begin(),nn.end());
   int used=0;
   for(auto [w,h0]:nn){
    if(used==8)break;
    const Hist&h=hist[h0];int e=E(h);ck(e==i-28,"energy group");Cut b=diag(h);
    for(auto&m:motifs){int n=m.tab[idx(m,h)];if(!n)continue;auto k=m.k;
     int l=e+k[2]-k[0]+28,r=e+k[3]-k[1]+28,u=e+k[3]-k[0]+28,v=e+k[2]-k[1]+28;
     I128 z=I128(q[l])+q[r]-q[u]-q[v];int64_t f=10LL*n*(z>=0?1:-1);
     b[l]-=f;b[r]-=f;b[u]+=f;b[v]+=f;
    }
    ck(dot(b,q)==w,"exact active sign cut equality");
    if(!seen.insert(b).second)continue;
    int re,rh;string rw;cf>>re>>rh>>rw;
    ck(bool(cf)&&re==e&&rh==h0&&rw==dec(w),"selected chronological provenance");
    ck(readcut(cf)==b,"selected exact sign vector");
    master.push_back(b);used++;added++;
   }
  }
  ck(!(cf>>junk),"selected no extra cuts");
  cout<<"ITER "<<it<<" master "<<prior<<" negatives "<<neg<<" zero "<<zeros<<" min "<<dec(mn)<<" max "<<dec(mx)<<" argmin "<<im<<" added "<<added<<" terms "<<terms<<" elapsed "<<elapsed()<<endl;
  if(it==18)ck(added==0&&neg==842&&dec(mn)=="-1161084280467456"&&prior==1277,"terminal exact stall");
  else ck(added>0&&neg>0,"prior continuation");
 }
 cout<<"FULL_KELLEY_EXACT_REPLAY PASS; terminal scoped NONWIN; no solver invoked. peak "<<rss()<<" elapsed "<<elapsed()<<endl;
}
