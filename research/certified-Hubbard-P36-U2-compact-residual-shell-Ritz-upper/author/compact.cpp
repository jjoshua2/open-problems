#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/evp.h>
#include <sys/resource.h>
using namespace std; using I=__int128_t; using U128=__uint128_t; 
constexpr int L=6,V=36,P=18,U=2;
constexpr uint64_t MCAP=1347056, CORE=3568, BASE=298480, SELECT=1048576, BMAX=64000000, NNZCAP=48000000, LINKCAP=35ULL*18*18;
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
struct CSR{vector<int32_t> ptr,ind;vector<int16_t> val;};
CSR build(const vector<Key>&ks,const string&prefix){
 unordered_map<Key,int,Hash> idx;idx.reserve(ks.size()*2);for(int i=0;i<(int)ks.size();i++)req(idx.emplace(ks[i],i).second,"index distinct");
 CSR A;A.ptr.reserve(ks.size()+1);A.ptr.push_back(0);A.ind.reserve(NNZCAP);A.val.reserve(NNZCAP);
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
 // Explicit conservative magnitude: nnz<=48M, |matrix entry| <=36*144+648=5832, |q|<=1e12,
 // all terms absolute<2.80e35<2^127. Exact signed128 throughout.
 CSR A{load<int32_t>(prefix+"-ptr.bin",MCAP+1),load<int32_t>(prefix+"-ind.bin",NNZCAP),load<int16_t>(prefix+"-val.bin",NNZCAP)};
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
  // r<=BASE*2*1e12 <2^60. den<2^112. Cross products<2^232; GMP exact.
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
constexpr uint64_t RAW_EXPECT=949854514, INNER_EXPECT=15919034, EXTERIOR_EXPECT=933935480;
constexpr U128 TERM_MASK=(U128(1)<<42)-1;
constexpr I TERM_OFFSET=I(1)<<41;
struct Record {uint64_t u,d;int64_t r;};
static_assert(sizeof(Record)==24&&sizeof(U128)==16);
string hex_digest(EVP_MD_CTX*ctx){
 unsigned char result[32];unsigned n=0;req(EVP_DigestFinal_ex(ctx,result,&n)==1&&n==32,"hash final");
 ostringstream x;for(auto c:result)x<<hex<<setw(2)<<setfill('0')<<int(c);return x.str();
}
string hash_bytes(const void*p,size_t n){
 EVP_MD_CTX*ctx=EVP_MD_CTX_new();req(ctx,"hash ctx");req(EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"hash init");
 req(EVP_DigestUpdate(ctx,p,n)==1,"hash bytes");string x=hex_digest(ctx);EVP_MD_CTX_free(ctx);return x;
}
I parseI(const string&s){req(!s.empty(),"I parse");bool neg=s[0]=='-';I out=0;for(size_t i=neg;i<s.size();i++){req(s[i]>='0'&&s[i]<='9'&&out<(I(1)<<120)/10,"I digit");out=10*out+s[i]-'0';}return neg?-out:out;}
pair<I,I> parentmoments(){
 ifstream f("parent-moments.tsv");string a,b,extra;req(bool(f>>a>>b)&&!(f>>extra),"parent moments file");I N=parseI(a),H=parseI(b);
 req(a=="266945264147128364931076372"&&b=="-390408960564279644926807316748","exact frozen parent moments");return {N,H};
}
U128 pack(Key k,int64_t r){
 req(!(k.u&~ALL)&&!(k.d&~ALL)&&r>=-I(U)*QMAX&&r<=I(U)*QMAX,"packed record range");
 I term=I(r)+TERM_OFFSET;req(term>=0&&U128(term)<=TERM_MASK,"term offset");
 U128 a=(U128(k.u)<<78)|(U128(k.d)<<42)|U128(term);
 req((a>>114)==0&&uint64_t(a>>78)==k.u&&uint64_t((a>>42)&ALL)==k.d&&I(a&TERM_MASK)-TERM_OFFSET==r,"packed roundtrip");
 return a;
}
Key unpackkey(U128 a){req((a>>114)==0,"packed high guard");return {uint64_t(a>>78),uint64_t((a>>42)&ALL)};}
int64_t unpackterm(U128 a){I r=I(a&TERM_MASK)-TERM_OFFSET;req(r>=-I(U)*QMAX&&r<=I(U)*QMAX&&r!=0,"packed raw term");return int64_t(r);}
void partitionselect(const vector<Key>&ks,const vector<int64_t>&q){
 req(ks.size()==BASE&&q.size()==BASE,"fixed parent support");req(all_of(q.begin(),q.end(),[](auto x){return x!=0;}),"frozen q nonzero");
 auto[N,H]=parentmoments();I n2=0;for(auto v:q)n2+=I(v)*v;req(n2==N,"parent norm exact");
 I minD=I(36*(-56)+324*U)*N-H;req(minD>0,"all exterior denominator positivity");
 unordered_set<Key,Hash> inside;inside.reserve(ks.size()*2);for(auto k:ks)inside.insert(k);
 static_assert(endian::native==endian::little);
 priority_queue<Ranked,vector<Ranked>,Better> heap;uint64_t allkeys=0,allnz=0,processed=0,suminner=0;I allR2=0;
 ofstream report("partitions.tsv");report<<"partition\tall_raw_legal\tpartition_internal\tpartition_exterior\tunique_keys\tnonzero\tr2\traw_packed_sha\taggregate_sha\n";
 for(int b=0;b<16;b++){
  double bt=elapsed();vector<U128>rec;rec.reserve(BMAX);uint64_t raw=0,internal=0;
  for(int i=0;i<(int)ks.size();i++){
   raw+=links(ks[i],[&](Key t,int v){
    if((hashkey(t)&15)!=unsigned(b))return;
    if(inside.contains(t)){internal++;return;}
    I r=I(v)*q[i];req(r>=-I(U)*QMAX&&r<=I(U)*QMAX,"raw term exact range");
    req(rec.size()<BMAX,"packed partition cap");rec.push_back(pack(t,int64_t(r)));
   });
   if((i+1)%65536==0)cout<<"PART "<<b<<" source "<<i+1<<" raw "<<raw<<" interior "<<internal<<" exterior "<<rec.size()<<" elapsed "<<elapsed()<<endl;
  }
  req(raw==RAW_EXPECT&&rec.size()<=BMAX,"complete literal raw pass");
  string rawsha=hash_bytes(rec.data(),rec.size()*sizeof(U128));
  sort(rec.begin(),rec.end());
  uint64_t unique=0,nz=0;I r2=0;
  EVP_MD_CTX* actx=EVP_MD_CTX_new();req(actx&&EVP_DigestInit_ex(actx,EVP_sha256(),nullptr)==1,"aggregate hash init");
  for(size_t i=0;i<rec.size();){
   U128 keybits=rec[i]>>42;Key k=unpackkey(rec[i]);check(k);req(!inside.contains(k)&&(hashkey(k)&15)==unsigned(b),"exterior membership");
   I r=0;size_t j=i;
   while(j<rec.size()&&(rec[j]>>42)==keybits){r+=I(unpackterm(rec[j]));j++;}
   req(r>=-I(BASE)*U*QMAX&&r<=I(BASE)*U*QMAX&&j-i<=BASE,"aggregate exact bound");
   int64_t rv=int64_t(r);Record agg{k.u,k.d,rv};req(EVP_DigestUpdate(actx,&agg,sizeof(agg))==1,"aggregate hash");unique++;
   I den=I(diag(k))*N-H;req(den>0&&U128(den)<(U128(1)<<112),"rank denominator");
   if(rv){nz++;I term=I(rv)*rv;req(r2<=I((U128(1)<<127)-1)-term,"r2 guard");r2+=term;
    Ranked a{k,rv,den};if(heap.size()<SELECT+1)heap.push(a);else if(Better{}(a,heap.top())){heap.pop();heap.push(a);}
   }
   i=j;
  }
  string aggsha=hex_digest(actx);EVP_MD_CTX_free(actx);
  processed+=rec.size();suminner+=internal;allkeys+=unique;allnz+=nz;req(allR2<=I((U128(1)<<127)-1)-r2,"total r2 guard");allR2+=r2;
  ostringstream row;row<<b<<'\t'<<raw<<'\t'<<internal<<'\t'<<rec.size()<<'\t'<<unique<<'\t'<<nz<<'\t'<<ds(r2)<<'\t'<<rawsha<<'\t'<<aggsha<<'\n';
  string receipt="partition-"+to_string(b)+"-receipt.tsv";{ofstream f(receipt);f<<row.str();f.flush();req(bool(f),"partition receipt flush");f.close();req(!f.fail(),"partition receipt close");}
  {ifstream f(receipt);string line;getline(f,line);req(line+"\n"==row.str(),"partition receipt re-read");}
  report<<row.str();report.flush();req(bool(report),"cumulative receipt");
  double sec=elapsed()-bt;cout<<"PART DONE "<<b<<" raw "<<raw<<" inside "<<internal<<" exterior "<<rec.size()<<" keys "<<unique<<" nz "<<nz<<" sec "<<sec<<" rawsha "<<rawsha<<" aggsha "<<aggsha<<endl;
  // First actual complete partition must forecast ≤2100s total selection, leaving 600s for projection.
  if(b==0){cout<<"FORECAST selection seconds "<<16*sec<<endl;req(16*sec<=2100,"first partition forecast");}
 }
 req(processed==EXTERIOR_EXPECT&&suminner==INNER_EXPECT&&processed+suminner==RAW_EXPECT&&allkeys<=processed&&allnz<=allkeys,"complete all16 exact partition visits");
 vector<Ranked>ranked;ranked.reserve(heap.size());while(!heap.empty()){ranked.push_back(heap.top());heap.pop();}sort(ranked.begin(),ranked.end(),Better{});
 req(ranked.size()==min<uint64_t>(allnz,SELECT+1),"complete global heap");
 ofstream f("ranked.tsv");req(bool(f),"rank output");size_t n=min<size_t>(ranked.size(),SELECT);
 for(size_t i=0;i<ranked.size();i++){auto a=ranked[i];f<<i<<'\t'<<a.k.u<<'\t'<<a.k.d<<'\t'<<a.r<<'\t'<<ds(a.den)<<'\t'<<(i<n?"keep":"first_excluded")<<'\n';}f.close();req(!f.fail(),"rank close");
 cout<<"SELECT DONE raw "<<RAW_EXPECT<<" inside "<<suminner<<" exterior "<<processed<<" total_keys "<<allkeys<<" nonzero "<<allnz<<" r2 "<<ds(allR2)<<" selected "<<n<<" elapsed "<<elapsed()<<endl;
}
struct Dir{Key k;int g;int64_t p;};
vector<Ranked> readranked(){
 ifstream f("ranked.tsv");req(bool(f),"rank read");vector<Ranked>out;out.reserve(SELECT);
 uint64_t i=0,j;Ranked r;string d,flag;bool excluded=false;Ranked prev{};
 while(f>>j>>r.k.u>>r.k.d>>r.r>>d>>flag){req(i==j&&!excluded,"rank order index");check(r.k);req(r.r!=0&&r.r>=-I(BASE)*U*QMAX&&r.r<=I(BASE)*U*QMAX,"rank r bound");r.den=parseI(d);req(r.den>0&&U128(r.den)<(U128(1)<<112),"rank denominator");
  if(i)req(Better{}(prev,r),"strict rank sorting");prev=r;i++;
  if(flag=="first_excluded"){req(out.size()==SELECT,"excluded index");excluded=true;continue;}
  req(flag=="keep"&&out.size()<SELECT,"keep index");out.push_back(r);
 }
 req(f.eof()&&!out.empty()&&out.size()<=SELECT,"rank file EOF");return out;
}
int64_t shellround(int64_t r,uint64_t m){
 req(m>0,"nonzero shell max");
 I num=-I(r)*QMAX;bool neg=num<0;U128 a=neg?-U128(num):U128(num),q=a/m,rem=a%m;
 if(2*rem>=m)q++;req(q<=QMAX,"direction magnitude");return neg?-int64_t(q):int64_t(q);
}
void project(const vector<Key>&ks,const vector<int64_t>&q){
 req(ks.size()==BASE&&q.size()==BASE,"parent fixed support");auto[N,H]=parentmoments();
 vector<Ranked> rank=readranked();array<uint64_t,113>maxr{};array<int,113>group{};group.fill(-1);
 for(auto a:rank){int K=kin(a.k.u)+kin(a.k.d);req(K>=-56&&K<=56,"kinetic shell range");maxr[K+56]=max(maxr[K+56],uint64_t(a.r<0?-a.r:a.r));req(a.den==I(diag(a.k))*N-H,"frozen rank denominator");}
 int G=1;for(int i=0;i<113;i++)if(maxr[i])group[i]=G++;req(G>=2&&G<=114,"group dimension");
 vector<Dir>dirs;dirs.reserve(ks.size()+rank.size());for(size_t i=0;i<ks.size();i++)dirs.push_back({ks[i],0,q[i]});
 for(auto a:rank){int k=kin(a.k.u)+kin(a.k.d)+56;dirs.push_back({a.k,group[k],shellround(a.r,maxr[k])});}
 req(dirs.size()<=MCAP,"compact union limit");
 vector<Ranked>().swap(rank);
 unordered_map<Key,int,Hash>idx;idx.reserve(dirs.size()*2);
 vector<I> norm(G,0),T(G*G,0);vector<uint64_t> gc(G,0);vector<int64_t> pm(G,0);
 ofstream f("directions.tsv");req(bool(f),"directions output");
 for(int i=0;i<(int)dirs.size();i++){auto a=dirs[i];req(idx.emplace(a.k,i).second,"distinct compact support");req(a.g>=0&&a.g<G&&a.p>=-int64_t(QMAX)&&a.p<=int64_t(QMAX),"p direction guard");norm[a.g]+=I(a.p)*a.p;gc[a.g]++;pm[a.g]=max(pm[a.g],a.p<0?-a.p:a.p);f<<a.k.u<<'\t'<<a.k.d<<'\t'<<a.g<<'\t'<<a.p<<'\n';}
 f.close();req(!f.fail(),"direction file close");
 ofstream g("groups.tsv");g<<"group\tK\tmax_residual\tcount\tmax_p\tnorm\n";g<<0<<"\tparent\t0\t"<<gc[0]<<'\t'<<pm[0]<<'\t'<<ds(norm[0])<<'\n';
 for(int k=0;k<113;k++)if(group[k]>0){int h=group[k];g<<h<<'\t'<<k-56<<'\t'<<maxr[k]<<'\t'<<gc[h]<<'\t'<<pm[h]<<'\t'<<ds(norm[h])<<'\n';}g.close();req(!g.fail(),"groups write");
 req(norm[0]==N,"parent norm check");for(int h=0;h<G;h++)req(norm[h]>0&&pm[h]==int64_t(QMAX),"nonzero shell direction");
 uint64_t raw=0,internal=0,maxrow=0;double pt=elapsed();
 for(int i=0;i<(int)dirs.size();i++){
  auto a=dirs[i];T[a.g*G+a.g]+=I(diag(a.k))*a.p*a.p;uint64_t retained=0;
  raw+=links(a.k,[&](Key t,int v){auto k=idx.find(t);if(k!=idx.end()){auto b=dirs[k->second];T[a.g*G+b.g]+=I(v)*a.p*b.p;retained++;}});
  internal+=retained;maxrow=max(maxrow,retained);
  if(i==255){double forecast=(elapsed()-pt)*dirs.size()/256.;cout<<"PROJECT PREVIEW rows256 forecast "<<forecast<<endl;req(forecast<=550,"projection throughput forecast");}
  if((i+1)%131072==0)cout<<"PROJECT progress "<<i+1<<" raw "<<raw<<" retained "<<internal<<" elapsed "<<elapsed()<<endl;
 }
 req(raw<=dirs.size()*LINKCAP&&!(internal&1)&&internal<=raw,"projection complete counts");
 for(int a=0;a<G;a++)for(int b=0;b<G;b++)req(T[a*G+b]==T[b*G+a],"projected exact symmetry");
 req(T[0]==H,"exact parent H36 check");
 ofstream t("projected-T.tsv");for(int a=0;a<G;a++){for(int b=0;b<G;b++)t<<(b?"\t":"")<<ds(T[a*G+b]);t<<'\n';}t.close();req(!t.fail(),"T write");
 ofstream nn("projected-N.tsv");for(auto a:norm)nn<<ds(a)<<'\n';nn.close();req(!nn.fail(),"N write");
 cout<<"PROJECT DONE rows "<<dirs.size()<<" groups "<<G<<" raw "<<raw<<" retained "<<internal<<" maxrow "<<maxrow<<" elapsed "<<elapsed()<<endl;
}
int main(int argc,char**argv){
 try{req(argc==2,"mode");init();string a=argv[1];auto ks=readkeys("parent-masks.tsv");auto q=readq("parent-q.txt",ks.size());
 if(a=="select")partitionselect(ks,q);else if(a=="project")project(ks,q);else throw runtime_error("mode");
 return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}
}
