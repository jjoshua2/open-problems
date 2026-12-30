#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include <queue>
#include <unordered_set>
#include <climits>
#include <openssl/sha.h>
#include <charconv>
#include <gmpxx.h>
#include <omp.h>
using namespace std; using cpp_int=mpz_class;
using U=uint32_t; using K=uint64_t; using I=int64_t;
struct Perm{array<int,16> p;};
struct Sym{int rep,sz; vector<Perm> perms; vector<int> hop;};
array<Sym,65536> sym; vector<int> reps;
K transform(K t,const Perm& p){K u=0;for(int j=0;j<16;j++)u|=((t>>(3*j))&7u)<<(3*p.p[j]);return u;}
K canon(int m,K t){K u=UINT64_MAX;for(auto &p:sym[m].perms)u=min(u,transform(t,p));return u;}
K key(int m,K t){return ((K)sym[m].rep<<48)|canon(m,t);}
int pop(int m){return __builtin_popcount((unsigned)m);}
void init(){
 vector<Perm> ps;for(int s:{1,-1})for(int a=0;a<16;a++){Perm p;for(int i=0;i<16;i++)p.p[i]=(a+s*i+16)%16;ps.push_back(p);}
 for(int m=0;m<65536;m++)if(pop(m)==8){
  vector<int> ms;int rep=65536;for(auto&p:ps){int mm=0;for(int j=0;j<16;j++)if(m&(1<<j))mm|=1<<p.p[j];ms.push_back(mm);rep=min(rep,mm);}
  auto &z=sym[m];z.rep=rep;for(int j=0;j<32;j++)if(ms[j]==rep)z.perms.push_back(ps[j]);sort(ms.begin(),ms.end());z.sz=unique(ms.begin(),ms.end())-ms.begin();if(rep==m)reps.push_back(m);
  for(int j=0;j<16;j++){int h=(j+1)%16;for(auto [a,b]:{pair(j,h),pair(h,j)})if((m&(1<<a))&&!(m&(1<<b))){int tmp=m^(1<<a),sg=(j==15?-1:1)*((pop(m&((1<<a)-1))+pop(tmp&((1<<b)-1)))%2?-1:1);assert(sg==1);z.hop.push_back(tmp|(1<<b));}}
 }
}
struct Row{K t;uint16_t m;uint8_t r,w;};
uint64_t fac[9];
cpp_int facG[9];
uint64_t tf(K t){uint64_t a=1;for(int h=0;h<16;h++)a*=fac[(t>>(3*h))&7];return a;}
template<class F> void en(int M,F func){
 auto rec=[&](auto self,int pos,int n,K t,int r)->void{
  if(pos==15){t|=(K)n<<45;for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)r,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)),r);
 };
 for(int r=0;r<=M;r++)rec(rec,0,r,0,r);
}
struct CompactMap{
 vector<K> keys;vector<U> vals;size_t mask;
 CompactMap(size_t cap):keys(cap,UINT64_MAX),vals(cap),mask(cap-1){assert(cap&&(cap&(cap-1))==0);}
 static K hash(K x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
 void put(K k,U v){assert(k!=UINT64_MAX);size_t i=hash(k)&mask;while(keys[i]!=UINT64_MAX){assert(keys[i]!=k);i=(i+1)&mask;}keys[i]=k;vals[i]=v;}
 U get(K k)const{size_t i=hash(k)&mask;while(keys[i]!=k){assert(keys[i]!=UINT64_MAX);i=(i+1)&mask;}return vals[i];}
};
struct Basis{
 int M;vector<Row> rows;CompactMap idx;uint64_t expanded=0,n;
 Basis(int m):M(m),idx(1ull<<(m==5?24:26)),n(0){assert(m==5||m==6);rows.reserve(m==5?8188064:30018404);
 en(m,[&](Row r){assert(n<UINT32_MAX);idx.put(((K)r.m<<48)|r.t,(U)n);rows.push_back(r);n++;expanded+=r.w;});
 uint64_t expected=12870;for(int j=1;j<=16;j++)expected=expected*(m+j)/j;assert(expanded==expected&&n==(m==5?8188064:30018404));
 cerr<<"basis "<<m<<" rows "<<n<<" expanded "<<expanded<<"\n";
 }
 U get(int m,K t)const{return idx.get(key(m,t));}
 void releaseRows(){vector<Row>().swap(rows);}
};
struct StreamHash{
 SHA256_CTX ctx;string buf;
 StreamHash(){SHA256_Init(&ctx);buf.reserve(1<<20);buf="[";}
 void update(I v,bool first){if(!first)buf.push_back(',');buf.push_back('"');char tmp[32];auto r=to_chars(tmp,tmp+32,v);assert(r.ec==errc());buf.append(tmp,r.ptr);buf.push_back('"');if(buf.size()>=(1<<20)){SHA256_Update(&ctx,buf.data(),buf.size());buf.clear();}}
 string finish(){buf.push_back(']');SHA256_Update(&ctx,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&ctx);static const char* digits="0123456789abcdef";string s;for(auto x:h){s.push_back(digits[x>>4]);s.push_back(digits[x&15]);}return s;}
};
vector<I> readq(string path){ifstream in(path);if(!in)throw runtime_error("read "+path);vector<I> q;char c;while(in.get(c))if(c=='"'){string s;getline(in,s,'"');q.push_back(stoll(s));}return q;}
void writeq(string path,const vector<I>& q){ofstream o(path);o<<"[";for(size_t i=0;i<q.size();i++){if(i)o<<",";o<<"\""<<q[i]<<"\"";}o<<"]";}
using J=__int128_t;using W=__uint128_t;
cpp_int big(W x){uint64_t v[2]={(uint64_t)x,(uint64_t)(x>>64)};cpp_int a;mpz_import(a.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,v);return a;}
cpp_int bigSigned(J x){return x>=0?big(W(x)):-big(W(-x));}
I checked(J x){assert(x>=-J(INT64_MAX)&&x<=J(INT64_MAX));return (I)x;}
J aval(const Basis& b,const vector<I>& x,Row r) {
 int k=r.r;I q=k<=b.M?x[b.get(r.m,r.t)]:0;J v=J(4*k-36)*q;
 if(k<=b.M)for(int j:sym[r.m].hop)v-=J(4)*x[b.get(j,r.t)];
 for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)v-=J(s)*n*x[b.get(r.m,r.t-d)];if(k<b.M)v-=J(s)*x[b.get(r.m,r.t+d)];}
 return v;
}
struct Entry{K key;J a;uint64_t weight;cpp_int score;};
bool better(const Entry&a,const Entry&b){return a.score!=b.score?a.score>b.score:a.key<b.key;}
struct Better { bool operator()(const Entry&a,const Entry&b)const{return better(a,b);} };
template<class F> void enrank(int rank,F func){
 auto rec=[&](auto self,int pos,int n,K t)->void{
  if(pos==15){t|=(K)n<<45;for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)rank,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)));
 };rec(rec,0,rank,0);
}
K to4(K t){K x=0;for(int h=0;h<16;h++)x|=((t>>(3*h))&7ull)<<(4*h);return x;}
K to3(K t){K x=0;for(int h=0;h<16;h++){K n=(t>>(4*h))&15ull;assert(n<=7);x|=n<<(3*h);}return x;}
K transform4(K t,const Perm&p){K x=0;for(int h=0;h<16;h++)x|=((t>>(4*h))&15ull)<<(4*p.p[h]);return x;}
struct Key80{K t;uint16_t m;bool operator==(const Key80&x)const{return t==x.t&&m==x.m;}};
struct H80{size_t operator()(const Key80&x)const{return CompactMap::hash(x.t^CompactMap::hash(x.m));}};
Key80 key4(int m,K t){K x=UINT64_MAX;for(auto&p:sym[m].perms)x=min(x,transform4(t,p));return {x,(uint16_t)sym[m].rep};}
int rank4(K t){int s=0;for(int h=0;h<16;h++)s+=(t>>(4*h))&15;return s;}
uint64_t weight4(Key80 r){K seen[32];int len=0;for(auto&p:sym[r.m].perms){K a=transform4(r.t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}uint64_t f=1;for(int h=0;h<16;h++)f*=fac[(r.t>>(4*h))&15];assert(fac[8]%f==0);return uint64_t(len)*sym[r.m].sz*(fac[8]/f);}
void preflight(){
 array<uint64_t,8> rows{},exp{};en(7,[&](Row r){rows[r.r]++;exp[r.r]+=r.w;});
 uint64_t n6=0,n7=0,e6=0,e7=0;for(int k=0;k<=7;k++){n7+=rows[k];e7+=exp[k];if(k<=6){n6+=rows[k];e6+=exp[k];}}
 assert(n6==30018404&&n7==98614844&&e6==960269310&&e7==3155170590&&rows[7]==68596440);
 uint64_t sel=65536,maxReach=40*sel,max8=16*sel;
 // Peak basis build/read: map (12 B/slot), row coords, source bank vector growth, q5 vector, qprime in place.
 uint64_t build=(1ull<<26)*12+n6*sizeof(Row)+2*n6*sizeof(I)+2*8188064*sizeof(I)+256*1024*1024;
 // Sparse phase: M6 key table, qprime bank, reach set generously 100 B/key, chart/selection/extra buffers.
 uint64_t sparse=(1ull<<26)*12+2*n6*sizeof(I)+maxReach*100+256*1024*1024;
 uint64_t mem=max(build,sparse);assert(mem<=uint64_t(3.5*1024*1024*1024));
 ofstream o("preflight.json");o<<"{\"M6Rows\":"<<n6<<",\"M6Expanded\":"<<e6<<",\"M7Rows\":"<<n7<<",\"M7Expanded\":"<<e7<<",\"rank7Rows\":"<<rows[7]<<",\"rank7Expanded\":"<<exp[7]<<",\"K\":"<<sel<<",\"maxReachable\":"<<maxReach<<",\"maxRank8\":"<<max8<<",\"conservativeBytes\":"<<mem<<"}\n";
}
struct Chart{
 vector<vector<pair<U,double>>> links;vector<double> coupling;double alpha;
 Chart(const vector<Entry>& sel,const unordered_map<K,U>& ix,cpp_int N0,cpp_int M0):links(sel.size()),coupling(sel.size()),alpha((M0.get_d()/N0.get_d())){
   size_t count=0;double N=N0.get_d();
   for(size_t i=0;i<sel.size();i++){
     const auto&r=sel[i];int m=r.key>>48;K t=r.key&((1ull<<48)-1);uint64_t wi=8*r.weight;
     coupling[i]=double(r.a)*sqrt(double(wi)/N);
     for(int j:sym[m].hop){auto it=ix.find(key(j,t));if(it==ix.end())continue;U z=it->second;uint64_t wj=8*sel[z].weight;
       // Literal all duplicate edges; check reverse aggregate exact metric symmetry.
       int c1=0,c2=0,mj=sel[z].key>>48;K tj=sel[z].key&((1ull<<48)-1);
       for(int h:sym[m].hop)if(key(h,t)==sel[z].key)c1++;
       for(int h:sym[mj].hop)if(key(h,tj)==r.key)c2++;
       assert(wi*c1==wj*c2);
       links[i].push_back({z,-4.*sqrt(double(wi)/wj)});count++;
     }
   }
   cerr<<"chart sparse directed links "<<count<<" dimension "<<sel.size()+1<<"\n";
 }
 void apply(const vector<double>&x,vector<double>&y)const{
   double a=alpha*x[0];for(size_t i=0;i<coupling.size();i++)a+=coupling[i]*x[i+1];y[0]=a;
   #pragma omp parallel for schedule(static)
   for(size_t i=0;i<coupling.size();i++){double a=coupling[i]*x[0]-8.*x[i+1];for(auto [j,c]:links[i])a+=c*x[j+1];y[i+1]=a;}
 }
};
double dot(const vector<double>&a,const vector<double>&b){double partial[2]={};
 #pragma omp parallel num_threads(2)
 {int t=omp_get_thread_num();size_t l=a.size()*t/2,u=a.size()*(t+1)/2;double v=0;for(size_t i=l;i<u;i++)v+=a[i]*b[i];partial[t]=v;}return partial[0]+partial[1];}
void scalev(vector<double>&a,double c){for(double&v:a)v*=c;}
void axpy(vector<double>&a,const vector<double>&b,double c){for(size_t i=0;i<a.size();i++)a[i]+=c*b[i];}
vector<J> propose(const vector<Entry>&sel,const unordered_map<K,U>&ix,cpp_int N0,cpp_int M0){
 Chart A(sel,ix,N0,M0);const int steps=80;size_t n=sel.size()+1;
 vector<double> start(n,0.),prev(n),v(n),w(n),alpha(steps),beta(steps);start[0]=1;v=start;
 for(int j=0;j<steps;j++){A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);alpha[j]=dot(v,w);axpy(w,v,-alpha[j]);beta[j]=sqrt(dot(w,w));assert(beta[j]>1e-12&&isfinite(beta[j]));scalev(w,1/beta[j]);prev.swap(v);v.swap(w);}
 ofstream tr("tridiagonal.txt");tr<<setprecision(17);for(int j=0;j<steps;j++)tr<<alpha[j]<<" "<<beta[j]<<"\n";tr.close();
 assert(system("OPENBLAS_NUM_THREADS=1 python3 diagonalize.py")==0);
 vector<double> coeff(steps);ifstream ci("coefficients.txt");for(double&c:coeff)assert(ci>>c);
 fill(prev.begin(),prev.end(),0.);v=start;vector<double>out(n,0.);
 for(int j=0;j<steps;j++){axpy(out,v,coeff[j]);if(j+1==steps)break;A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);axpy(w,v,-alpha[j]);scalev(w,1/beta[j]);prev.swap(v);v.swap(w);}
 assert(isfinite(out[0])&&out[0]!=0);vector<J> delta(sel.size());
 for(size_t i=0;i<sel.size();i++){
   long double x=(long double)out[i+1]/out[0]*sqrtl((long double)N0.get_d()/(8*sel[i].weight));
   assert(isfinite(x)&&fabsl(x)<ldexpl(1.L,110));
   delta[i]=(J)roundl(x);
 }
 ofstream ds("delta.json");ds<<"[";for(size_t i=0;i<delta.size();i++){if(i)ds<<",";ds<<"\""<<bigSigned(delta[i])<<"\"";}ds<<"]";ds.close();cerr<<"sole delta frozen, base coefficient "<<setprecision(17)<<out[0]<<"\n";return delta;
}
J deltaAt(int m,K t,const unordered_map<K,U>&ix,const vector<J>&d){auto it=ix.find(key(m,to3(t)));return it==ix.end()?0:d[it->second];}
J adelta(Key80 r,int rank,const unordered_map<K,U>&ix,const vector<J>&delta){
 J v=0;int m=r.m;K t=r.t;
 if(rank==7){v=J(-8)*deltaAt(m,t,ix,delta);for(int j:sym[m].hop)v-=J(4)*deltaAt(j,t,ix,delta);}
 if(rank==6)for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*deltaAt(m,t+(1ull<<(4*h)),ix,delta);}
 if(rank==8)for(int h=0;h<16;h++){int n=(t>>(4*h))&15,s=(m&(1<<h))?3:-3;if(n)v-=J(s)*n*deltaAt(m,t-(1ull<<(4*h)),ix,delta);}
 return v;
}
void exact(){
 Basis b(6);
 string parent=getenv("AP16_PARENT_DIR")?getenv("AP16_PARENT_DIR"):"/tmp/ap16_center_m5";
 string control=getenv("AP16_CONTROL_DIR")?getenv("AP16_CONTROL_DIR"):"/tmp/ap16_m5_residual";
 auto q=readq(parent+"/q5.json"),base=readq(control+"/bank6.json");assert(q.size()==8188064&&base.size()==b.n);
 I maxbase=0;
 for(size_t i=0;i<base.size();i++){assert((i<q.size())==(b.rows[i].r<=5));I x=i<q.size()?q[i]:0;assert(abs(x)<=1000000000000LL&&abs(base[i])<=190000000000000LL);base[i]=checked(-J(32204)*x-J(1086)*base[i]);maxbase=max(maxbase,abs(base[i]));}
 vector<I>().swap(q);b.releaseRows();
 // A full row absolute bound for ranks<=8, and rank7 exterior uses downward only.
 assert(maxbase>0&&J(maxbase)*204<(J(1)<<72));
 J bound=J(maxbase)*21;cerr<<"signed128 preflight maxAbsBase "<<maxbase<<", rank7 row bound "<<bigSigned(bound)<<", full row bound "<<bigSigned(J(maxbase)*204)<<"\n";
 cpp_int N0,M0,S0,expectedRank7;ifstream pin("parent-exact.txt");pin>>N0>>M0>>S0>>expectedRank7;assert(pin&&N0>0&&S0>0);
 priority_queue<Entry,vector<Entry>,Better> heap;const size_t Ksel=65536;
 uint64_t count=0,expanded=0,nonzero=0;cpp_int total=0;
 enrank(7,[&](Row r){
   J a=aval(b,base,r);uint64_t g=tf(r.t);assert(fac[7]%g==0);uint64_t w=uint64_t(r.w)*(fac[7]/g);J aa=a<0?-a:a;assert(aa<=bound);cpp_int z=bigSigned(a);cpp_int score=z*z*w;
   count++;expanded+=r.w;if(!score)return;nonzero++;
   total+=score;
   Entry x{((K)r.m<<48)|r.t,a,w,score};if(heap.size()<Ksel)heap.push(x);else if(better(x,heap.top())){heap.pop();heap.push(x);}
 });
 assert(count==68596440&&expanded==2194901280&&heap.size()==Ksel&&total==expectedRank7);
 vector<Entry> sel;while(!heap.empty()){sel.push_back(heap.top());heap.pop();}sort(sel.begin(),sel.end(),better);
 unordered_map<K,U> ix;ix.reserve(sel.size()*2);cpp_int captured=0;ofstream f("selection.tsv");
 f<<"key\tAqprime\tweight7\tscore\n";for(size_t i=0;i<sel.size();i++){auto r=sel[i];assert(ix.emplace(r.key,i).second);f<<r.key<<"\t"<<bigSigned(r.a)<<"\t"<<r.weight<<"\t"<<r.score<<"\n";captured+=r.score;}f.close();
 ofstream sr("selection-receipt.json");sr<<"{\"rank7Rows\":"<<count<<",\"expanded\":"<<expanded<<",\"nonzero\":"<<nonzero<<",\"selected\":"<<sel.size()<<",\"maxAbsBase\":"<<maxbase<<",\"scoreTotal\":\""<<total<<"\",\"scoreCaptured\":\""<<captured<<"\"}\n";sr.close();
 assert(system("sha256sum selection.tsv > selection.sha256")==0);cerr<<"selection frozen "<<sel.size()<<" rows\n";
 auto delta=propose(sel,ix,N0,M0);
 unordered_set<Key80,H80> reach;reach.reserve(Ksel*40);
 for(auto r:sel){int m=r.key>>48;K t=to4(r.key&((1ull<<48)-1));
  reach.insert(key4(m,t));for(int j:sym[m].hop)reach.insert(key4(j,t));
  for(int h=0;h<16;h++){K step=1ull<<(4*h);if((t>>(4*h))&15)reach.insert(key4(m,t-step));reach.insert(key4(m,t+step));}
 }
 assert(reach.size()<=40*Ksel);array<array<cpp_int,6>,9> sums{};array<uint64_t,9> counts{},exp{};J maxd=0,maxAd=0;for(J x:delta)maxd=max(maxd,x<0?-x:x);assert(maxd<(J(1)<<110)&&maxd*204<(J(1)<<118));
 for(auto r:reach){int rank=rank4(r.t);assert(rank>=6&&rank<=8);uint64_t w=weight4(r); // includes 8! metric
   J d=rank==7?deltaAt(r.m,r.t,ix,delta):0;
   J ad=adelta(r,rank,ix,delta);maxAd=max(maxAd,ad<0?-ad:ad);J aq=rank<=7?aval(b,base,Row{to3(r.t),r.m,(uint8_t)rank,0}):0;
   I q0=rank==6?base[b.get(r.m,to3(r.t))]:0;
   cpp_int ww(w),dd=bigSigned(d),aa=bigSigned(ad),aq0=bigSigned(aq);
   sums[rank][0]+=ww*dd*dd;sums[rank][1]+=ww*dd*aq0;sums[rank][2]+=ww*q0*aa;sums[rank][3]+=ww*dd*aa;sums[rank][4]+=ww*aq0*aa;sums[rank][5]+=ww*aa*aa;
   counts[rank]++;
   // Disjoint physical orbit expansion from w times prod factorial /8!
   uint64_t ff=1;for(int h=0;h<16;h++)ff*=fac[(r.t>>(4*h))&15];assert((w*ff)%fac[8]==0);exp[rank]+=w*ff/fac[8];
 }
 assert(counts[8]<=16*Ksel);
 array<cpp_int,6> corr{};ofstream o("correction.json");o<<"{\"reachableRows\":"<<reach.size()<<",\"maxAbsDelta\":"<<bigSigned(maxd)<<",\"maxAbsAdelta\":"<<bigSigned(maxAd)<<",\"ranks\":[";
 for(int k=6;k<=8;k++){if(k>6)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<counts[k]<<",\"expanded\":"<<exp[k]<<",\"moments\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";corr[j]+=sums[k][j];}o<<"]}";}
 assert(corr[1]==corr[2]&&sums[8][5]>0);
 o<<"],\"corrections\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<corr[j]<<"\"";}
 o<<"],\"N\":\""<<N0+corr[0]<<"\",\"M\":\""<<M0+2*corr[1]+corr[3]<<"\",\"S\":\""<<S0+2*corr[4]+corr[5]<<"\"}\n";
 cerr<<"exact sparse complete rows "<<reach.size()<<" rank8 "<<counts[8]<<"\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=8;j++)fac[j]=fac[j-1]*j;if(string(argv[1])=="preflight")preflight();else if(string(argv[1])=="exact")exact();else return 2;}
