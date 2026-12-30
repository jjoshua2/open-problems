#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/evp.h>
#include <sys/resource.h>
using namespace std; using I=__int128_t; using U128=__uint128_t; 
constexpr int L=6,V=36,P=18,U=2;
constexpr uint64_t MCAP=36336, CORE=3568, SELECT=32768, BMAX=2000000, NNZCAP=20000000, LINKCAP=35ULL*18*18;
constexpr uint64_t QMAX=1000000000000ULL;
struct Key{uint64_t u,d;bool operator==(const Key&o)const{return u==o.u&&d==o.d;}bool operator<(const Key&o)const{return tie(u,d)<tie(o.u,o.d);}};
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
uint64_t hashkey(Key k){return mix(k.u)^std::rotl(mix(k.d),23);}
struct Hash{size_t operator()(Key k)const{return hashkey(k);}};
int E[V],add[V][V],sub[V][V];
uint64_t ALL=(1ULL<<V)-1;auto start=chrono::steady_clock::now();double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
void req(bool c,const char*m){if(!c)throw runtime_error(m);}
string ds(I x){if(!x)return "0";bool neg=x<0;U128 a=neg?-U128(x):U128(x);string s;while(a){s+=char('0'+a%10);a/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
int pop(uint64_t a){return __builtin_popcountll(a);}
int kin(uint64_t a){int s=0;while(a){int i=__builtin_ctzll(a);a&=a-1;s+=E[i];}return s;}
int momentum(uint64_t a){int x=0,y=0;while(a){int i=__builtin_ctzll(a);a&=a-1;x+=i/6;y+=i%6;}return (x%6)*6+y%6;}
int diag(Key k){return 36*(kin(k.u)+kin(k.d))+324*U;}
void check(Key k){req(!(k.u&~ALL)&&!(k.d&~ALL)&&pop(k.u)==P&&pop(k.d)==P,"physical masks");req(add[momentum(k.u)][momentum(k.d)]==0,"K0");}
int signbetween(uint64_t a,int x,int y){req(x!=y,"nontrivial hop");uint64_t between=((1ULL<<max(x,y))-1)^((1ULL<<(min(x,y)+1))-1);return (pop(a&between)&1)?-1:1;}
int explicit_sign(uint64_t a,int x,int y){int s=(pop(a&((1ULL<<x)-1))&1)?-1:1; a^=(1ULL<<x);return (pop(a&((1ULL<<y)-1))&1)?-s:s;}
void init(){
 int z[]={2,1,-1,-2,-1,1};int c[9]={};
 for(int k=0;k<V;k++){E[k]=-z[k/6]-z[k%6];c[E[k]+4]++;for(int q=0;q<V;q++){add[k][q]=((k/6+q/6)%6)*6+(k%6+q%6)%6;sub[k][q]=((k/6-q/6+6)%6)*6+(k%6-q%6+6)%6;}}
 int expected[]={1,4,4,4,10,4,4,4,1};for(int j=0;j<9;j++)req(c[j]==expected[j],"shell degeneracy");
 // Exhaustive exact 6-orbital CAR fixture; all occupied->vacant hops by independent remove/insert sign.
 uint64_t cases=0;for(uint64_t a=0;a<64;a++)for(int i=0;i<6;i++)if(a>>i&1)for(int j=0;j<6;j++)if(!(a>>j&1)){req(signbetween(a,i,j)==explicit_sign(a,i,j),"CAR fixture");cases++;}
 cout<<"STRUCTURE shell degeneracy 1 4 4 4 10 4 4 4 1; CAR fixture "<<cases<<" cases"<<endl;
}
template<class F> uint64_t links(Key k,F cb){
 // Each Q determines one legal hop per species (opposite Q). Each final determinant uniquely identifies both hops.
 uint64_t n=0;array<pair<uint64_t,int>,18> us,ds_;
 for(int q=1;q<V;q++){
  int nu=0,nd=0;
  for(uint64_t a=k.u;a;a&=a-1){int i=__builtin_ctzll(a),j=add[i][q];if(!(k.u>>j&1))us[nu++]={k.u^((1ULL<<i)|(1ULL<<j)),signbetween(k.u,i,j)};}
  for(uint64_t a=k.d;a;a&=a-1){int i=__builtin_ctzll(a),j=sub[i][q];if(!(k.d>>j&1))ds_[nd++]={k.d^((1ULL<<i)|(1ULL<<j)),signbetween(k.d,i,j)};}
  n+=uint64_t(nu)*nd;
  for(int i=0;i<nu;i++)for(int j=0;j<nd;j++)cb(Key{us[i].first,ds_[j].first},U*us[i].second*ds_[j].second);
 }
 req(n<=LINKCAP,"legal raw link cap");return n;
}
vector<Key> core(){
 uint64_t neg=0;vector<int> zero;
 for(int k=0;k<V;k++){if(E[k]<0)neg|=1ULL<<k;if(!E[k])zero.push_back(k);}
 req(pop(neg)==13&&zero.size()==10&&kin(neg)==-28,"Fermi core");
 vector<uint64_t>a;
 for(int m=0;m<(1<<10);m++)if(__builtin_popcount(m)==5){uint64_t v=neg;for(int j=0;j<10;j++)if(m>>j&1)v|=1ULL<<zero[j];a.push_back(v);}
 sort(a.begin(),a.end());req(a.size()==252,"species core size");set<int> mom;for(auto x:a)mom.insert(momentum(x));req(mom.size()==18,"momentum classes");
 vector<Key> out;for(auto u:a)for(auto d:a)if(add[momentum(u)][momentum(d)]==0){Key k{u,d};check(k);out.push_back(k);}
 req(out.size()==CORE&&is_sorted(out.begin(),out.end()),"complete K0 core");return out;
}
void writekeys(const string&file,const vector<Key>&ks){ofstream f(file);for(auto k:ks)f<<k.u<<'\t'<<k.d<<'\n';req(bool(f),"write keys");}
vector<Key> readkeys(const string&file){ifstream f(file);req(bool(f),"key input");vector<Key>ks;Key k;while(f>>k.u>>k.d){check(k);ks.push_back(k);}req(f.eof()&&!ks.empty()&&ks.size()<=MCAP,"key file");set<Key>unique(ks.begin(),ks.end());req(unique.size()==ks.size(),"distinct keys");return ks;}
vector<int64_t> readq(const string&f,size_t n){ifstream in(f);req(bool(in),"q input");vector<int64_t>q;int64_t v;while(in>>v){req(v>=-int64_t(QMAX)&&v<=int64_t(QMAX),"q magnitude");q.push_back(v);}req(in.eof()&&q.size()==n,"q length");req(any_of(q.begin(),q.end(),[](auto x){return x!=0;}),"q nonzero");req(any_of(q.begin(),q.end(),[](auto x){return x==int64_t(QMAX)||x==-int64_t(QMAX);}),"q scale max");return q;}
template<class T> void save(const string&f,const vector<T>&a){ofstream o(f,ios::binary);o.write((const char*)a.data(),a.size()*sizeof(T));req(bool(o),"binary write");}
template<class T> vector<T> load(const string&f,uint64_t cap){ifstream i(f,ios::binary|ios::ate);req(bool(i),"binary read");auto len=i.tellg();req(len>=0&&uint64_t(len)%sizeof(T)==0&&uint64_t(len)/sizeof(T)<=cap,"binary shape");vector<T>a(size_t(len)/sizeof(T));i.seekg(0);i.read((char*)a.data(),len);req(bool(i),"binary read data");return a;}
struct CSR{vector<int32_t> ptr,ind,val;};
CSR build(const vector<Key>&ks,const string&prefix){
 unordered_map<Key,int,Hash> idx;idx.reserve(ks.size()*2);for(int i=0;i<(int)ks.size();i++)req(idx.emplace(ks[i],i).second,"index distinct");
 CSR A;A.ptr.reserve(ks.size()+1);A.ptr.push_back(0);A.ind.reserve(1000000);A.val.reserve(1000000);
 uint64_t raw=0,kept=0,maxrow=0;double rowstart=elapsed();
 for(int i=0;i<(int)ks.size();i++){
  vector<pair<int,int>> row;row.reserve(4096);row.emplace_back(i,diag(ks[i]));
  raw+=links(ks[i],[&](Key t,int v){auto f=idx.find(t);if(f!=idx.end())row.emplace_back(f->second,v);});
  sort(row.begin(),row.end());req(adjacent_find(row.begin(),row.end(),[](auto a,auto b){return a.first==b.first;})==row.end(),"unique row transition");
  req(A.ind.size()+row.size()<=NNZCAP,"CSR nnz cap");maxrow=max(maxrow,uint64_t(row.size()));kept+=row.size()-1;
  for(auto [j,v]:row){A.ind.push_back(j);A.val.push_back(v);}
  A.ptr.push_back(A.ind.size());
  if(i==255){
   double s=elapsed()-rowstart,est=s*ks.size()/256.;cout<<"CSR PREVIEW "<<prefix<<" rows256 seconds "<<s<<" projected build seconds "<<est<<" partial nnz "<<A.ind.size()<<endl;
   req(est<1500,"CSR throughput forecast cap");
  }
 }
 req(raw<=ks.size()*LINKCAP&&A.ind.size()==kept+ks.size(),"CSR complete count");
 uint64_t reverse=0;for(int i=0;i<(int)ks.size();i++)for(int p=A.ptr[i];p<A.ptr[i+1];p++){
  int j=A.ind[p],v=A.val[p];if(j==i){req(v==diag(ks[i]),"diagonal");continue;}req(abs(v)==U,"offdiag U");auto b=A.ind.begin()+A.ptr[j],e=A.ind.begin()+A.ptr[j+1],it=lower_bound(b,e,i);req(it!=e&&*it==i&&A.val[it-A.ind.begin()]==v,"reverse symmetry");reverse++;
 }
 req(reverse==kept&&!(reverse&1),"reverse count");
 save(prefix+"-ptr.bin",A.ptr);save(prefix+"-ind.bin",A.ind);save(prefix+"-val.bin",A.val);
 cout<<"CSR DONE "<<prefix<<" rows "<<ks.size()<<" nnz "<<A.ind.size()<<" raw_legal "<<raw<<" kept_directed "<<kept<<" maxrow "<<maxrow<<" reverse "<<reverse<<" elapsed "<<elapsed()<<endl;
 return A;
}
pair<I,I> score(const vector<Key>&ks,const vector<int64_t>&q,const string&prefix,bool physical_replay){
 // Explicit conservative magnitude: nnz<=20M, |matrix entry| <=36*144+648=5832, |q|<=1e12,
 // all terms absolute<1.17e35<2^127. Exact signed128 throughout.
 CSR A{load<int32_t>(prefix+"-ptr.bin",MCAP+1),load<int32_t>(prefix+"-ind.bin",NNZCAP),load<int32_t>(prefix+"-val.bin",NNZCAP)};
 req(A.ptr.size()==ks.size()+1&&A.ind.size()==A.val.size()&&A.ptr.front()==0&&A.ptr.back()==(int)A.ind.size(),"CSR score dimensions");
 I N=0,H=0;for(int i=0;i<(int)ks.size();i++){N+=I(q[i])*q[i];for(int p=A.ptr[i];p<A.ptr[i+1];p++){int j=A.ind[p];req(j>=0&&j<(int)ks.size()&&abs(A.val[p])<=5832,"CSR score entry");H+=I(A.val[p])*q[i]*q[j];}}
 req(N>0,"positive norm");
 if(physical_replay){
  unordered_map<Key,int,Hash>idx;idx.reserve(ks.size()*2);for(int i=0;i<(int)ks.size();i++)idx.emplace(ks[i],i);
  I H2=0;uint64_t n=0;for(int i=0;i<(int)ks.size();i++){H2+=I(diag(ks[i]))*q[i]*q[i];links(ks[i],[&](Key t,int v){auto f=idx.find(t);if(f!=idx.end()){int j=f->second;H2+=I(v)*q[i]*q[j];n++;}});}
  req(H2==H&&n+ks.size()==A.ind.size(),"complete direct physical score");
  cout<<"EXACT physical replay directed "<<n<<endl;
 }
 ofstream f(prefix+"-moments.tsv");f<<ds(N)<<'\t'<<ds(H)<<'\n';req(bool(f),"moments write");
 cout<<"EXACT "<<prefix<<" N "<<ds(N)<<" H36 "<<ds(H)<<" elapsed "<<elapsed()<<endl;return {N,H};
}
mpz_class wide(U128 a){uint64_t limbs[2]={uint64_t(a),uint64_t(a>>64)};mpz_class z;mpz_import(z.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,limbs);return z;}
struct Ranked{Key k; int64_t r; I den;};
struct Better{
 bool operator()(const Ranked&a,const Ranked&b)const {
  // r<=CORE*2*1e12 <2^53. den<2^112. Cross products<2^218; GMP exact.
  U128 ar=a.r<0?-U128(a.r):U128(a.r),br=b.r<0?-U128(b.r):U128(b.r);
  mpz_class l=wide(ar*ar)*wide(U128(b.den)),rr=wide(br*br)*wide(U128(a.den));
  if(l!=rr)return l>rr;return a.k<b.k;
 }
};
string hash_records(const vector<pair<Key,int64_t>>&a){
 EVP_MD_CTX* ctx=EVP_MD_CTX_new();req(ctx,"hash ctx");req(EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"hash init");
 for(auto &[k,r]:a){uint64_t d[3]={k.u,k.d,uint64_t(r)};req(EVP_DigestUpdate(ctx,d,sizeof(d))==1,"hash update");}
 unsigned char result[32];unsigned len=0;req(EVP_DigestFinal_ex(ctx,result,&len)==1&&len==32,"hash final");EVP_MD_CTX_free(ctx);
 ostringstream f;for(auto c:result)f<<hex<<setw(2)<<setfill('0')<<int(c);return f.str();
}
void select(const vector<Key>&ks,const vector<int64_t>&q){
 req(ks==core()&&ks.size()==CORE,"fixed core exact");
 auto[N,H]=score(ks,q,"core",false);
 req(H<0,"core negative energy");
 unordered_set<Key,Hash> inside;inside.reserve(ks.size()*2);for(auto k:ks)inside.insert(k);
 // Verify denominator at lowest possible exterior kinetic and all entries later, no fallback.
 I minD=I(36*(-56)+324*U)*N-H;req(minD>0,"all exterior denominators positive");
 priority_queue<Ranked,vector<Ranked>,Better> heap;uint64_t sumExteriorVisits=0,sumKeys=0,sumNonzero=0,refRaw=0,refInner=0;I allR2=0;
 ofstream receipts("buckets.tsv");req(bool(receipts),"bucket file");
 receipts<<"bucket\tall_raw_legal\tcore_internal_directed\tbucket_exterior_visits\tunique_keys\tnonzero\tS_r2\tsha256_records_u64_d64_i64_LE\n";
 for(int b=0;b<16;b++){
  auto bt=elapsed();unordered_map<Key,int64_t,Hash> residual;residual.reserve(1000000);
  uint64_t raw=0,inner=0,visits=0;
  for(int i=0;i<(int)ks.size();i++){
   raw+=links(ks[i],[&](Key t,int v){
    if(inside.contains(t)){inner++;return;}
    if((hashkey(t)&15)!=unsigned(b))return;
    visits++;auto[f,fresh]=residual.try_emplace(t,0);req(residual.size()<=BMAX,"bucket key cap");
    I z=I(f->second)+I(v)*q[i];req(z>=-I(CORE)*U*QMAX&&z<=I(CORE)*U*QMAX,"exact residual guard");f->second=int64_t(z);
   });
  }
  req(raw<=CORE*LINKCAP,"bucket raw cap");if(b==0){refRaw=raw;refInner=inner;}else req(raw==refRaw&&inner==refInner,"same full pass");
  vector<pair<Key,int64_t>> sorted;sorted.reserve(residual.size());for(auto p:residual)sorted.push_back(p);sort(sorted.begin(),sorted.end(),[](auto&a,auto&b){return a.first<b.first;});
  string sha=hash_records(sorted);I r2=0;uint64_t nonzero=0;
  for(auto &[k,r]:sorted){
   check(k);req(!inside.contains(k)&&(hashkey(k)&15)==unsigned(b),"complete residual membership");
   I den=I(diag(k))*N-H;req(den>0&&U128(den)<(U128(1)<<112),"denominator rank guard");
   if(!r)continue;nonzero++;I term=I(r)*r;req(r2<=I((U128(1)<<127)-1)-term,"bucket r2 overflow");r2+=term;
   Ranked a{k,r,den};if(heap.size()<SELECT+1)heap.push(a);else if(Better{}(a,heap.top())){heap.pop();heap.push(a);}
  }
  sumExteriorVisits+=visits;sumKeys+=sorted.size();sumNonzero+=nonzero;req(allR2<=I((U128(1)<<127)-1)-r2,"total r2 overflow");allR2+=r2;
  receipts<<b<<'\t'<<raw<<'\t'<<inner<<'\t'<<visits<<'\t'<<sorted.size()<<'\t'<<nonzero<<'\t'<<ds(r2)<<'\t'<<sha<<'\n';receipts.flush();
  double sec=elapsed()-bt;cout<<"BUCKET "<<b<<" legal "<<raw<<" inner "<<inner<<" visits "<<visits<<" keys "<<sorted.size()<<" nonzero "<<nonzero<<" sec "<<sec<<" sha "<<sha<<endl;
  if(b==0)req(sec*16<1500,"bucket throughput forecast cap");
 }
 req(sumExteriorVisits==refRaw-refInner,"all exterior visit partition");
 vector<Ranked>ranked;while(!heap.empty()){ranked.push_back(heap.top());heap.pop();}
 sort(ranked.begin(),ranked.end(),Better{});
 req(ranked.size()==min<uint64_t>(sumNonzero,SELECT+1),"ranking heap census");
 ofstream f("ranked.tsv");req(bool(f),"ranked file");
 vector<Key>out=ks;size_t n=min<size_t>(ranked.size(),SELECT);
 for(size_t i=0;i<ranked.size();i++){auto a=ranked[i];f<<i<<'\t'<<a.k.u<<'\t'<<a.k.d<<'\t'<<a.r<<'\t'<<ds(a.den)<<'\t'<<(i<n?"keep":"first_excluded")<<'\n';if(i<n)out.push_back(a.k);}
 req(out.size()==CORE+n&&out.size()<=MCAP,"union cap");writekeys("union-masks.tsv",out);
 cout<<"SELECT DONE raw_legal "<<refRaw<<" internal "<<refInner<<" exterior_visits "<<sumExteriorVisits<<" total_keys "<<sumKeys<<" nonzero "<<sumNonzero<<" r2 "<<ds(allR2)<<" selected "<<n<<" elapsed "<<elapsed()<<endl;
}
int main(int argc,char**argv){
 try{req(argc==2,"mode");init();string a=argv[1];
 if(a=="core"){auto ks=core();writekeys("core-masks.tsv",ks);build(ks,"core");}
 else if(a=="core-score"){auto ks=readkeys("core-masks.tsv");req(ks==core(),"core score census");score(ks,readq("core-q.txt",ks.size()),"core",true);}
 else if(a=="select"){auto ks=readkeys("core-masks.tsv");select(ks,readq("core-q.txt",ks.size()));}
 else if(a=="union"){auto ks=readkeys("union-masks.tsv");auto c=core();req(ks.size()>=c.size()&&equal(c.begin(),c.end(),ks.begin()),"union core prefix");build(ks,"union");}
 else if(a=="union-score"){auto ks=readkeys("union-masks.tsv");score(ks,readq("union-q.txt",ks.size()),"union",true);}
 else throw runtime_error("mode");
 return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}
}
