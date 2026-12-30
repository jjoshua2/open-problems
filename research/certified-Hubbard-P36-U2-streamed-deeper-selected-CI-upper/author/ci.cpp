#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/evp.h>
#include <sys/resource.h>
using namespace std; using I=__int128_t; using U128=__uint128_t; 
constexpr int L=6,V=36,P=18,U=2;
constexpr uint64_t MCAP=298480, CORE=3568, BASE=36336, SELECT=262144, BMAX=4000000, NNZCAP=48000000, LINKCAP=35ULL*18*18;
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
  // r<=BASE*2*1e12 <2^57. den<2^112. Cross products<2^226; GMP exact.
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
constexpr uint64_t RAW_EXPECT=116480276, INNER_EXPECT=1381130, EXTERIOR_EXPECT=115099146;
struct Record {uint64_t u,d;int64_t r;};
static_assert(sizeof(Record)==24);
string hex_digest(EVP_MD_CTX*ctx){
 unsigned char result[32];unsigned n=0;req(EVP_DigestFinal_ex(ctx,result,&n)==1&&n==32,"hash final");
 ostringstream x;for(auto c:result)x<<hex<<setw(2)<<setfill('0')<<int(c);return x.str();
}
string hash_bytes(const void*p,size_t n){
 EVP_MD_CTX*ctx=EVP_MD_CTX_new();req(ctx,"hash ctx");req(EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"hash init");
 req(EVP_DigestUpdate(ctx,p,n)==1,"hash bytes");string x=hex_digest(ctx);EVP_MD_CTX_free(ctx);return x;
}
string hash_file(const string&file){
 EVP_MD_CTX*ctx=EVP_MD_CTX_new();req(ctx,"hash ctx");req(EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"hash init");
 ifstream f(file,ios::binary);req(bool(f),"hash file input");vector<char>b(1<<20);
 while(f){f.read(b.data(),b.size());auto n=f.gcount();if(n)req(EVP_DigestUpdate(ctx,b.data(),n)==1,"file hash");}
 req(f.eof(),"file hash EOF");string x=hex_digest(ctx);EVP_MD_CTX_free(ctx);return x;
}
I parseI(const string&s){req(!s.empty(),"I parse");bool neg=s[0]=='-';I out=0;for(size_t i=neg;i<s.size();i++){req(s[i]>='0'&&s[i]<='9'&&out<(I(1)<<120)/10,"I digit");out=10*out+s[i]-'0';}return neg?-out:out;}
pair<I,I> parentmoments(){
 ifstream f("parent-moments.tsv");string a,b,extra;req(bool(f>>a>>b)&&!(f>>extra),"parent moments file");I N=parseI(a),H=parseI(b);
 req(a=="279275830372239725734238759"&&b=="-403129702721194150929663544868","exact frozen parent moments");return {N,H};
}
string spillname(int k){ostringstream s;s<<"spill-"<<setw(2)<<setfill('0')<<k<<".bin";return s.str();}
void streamselect(const vector<Key>&ks,const vector<int64_t>&q){
 req(ks.size()==BASE&&q.size()==BASE,"fixed parent support");req(all_of(q.begin(),q.end(),[](auto x){return x!=0;}),"frozen parent q nonzero");
 auto[N,H]=parentmoments();I n2=0;for(auto v:q)n2+=I(v)*v;req(n2==N,"parent norm exact");
 I minD=I(36*(-56)+324*U)*N-H;req(minD>0,"all exterior denominators positive");
 unordered_set<Key,Hash> inside;inside.reserve(ks.size()*2);for(auto k:ks)inside.insert(k);
 // 64 fixed buffered spill files, one exact complete literal traversal. No trimming prior to full aggregate.
 static_assert(endian::native==endian::little);
 array<ofstream,64> fs;array<vector<char>,64> buffers;array<uint64_t,64>counts{};
 for(int b=0;b<64;b++){buffers[b].resize(1<<20);fs[b].rdbuf()->pubsetbuf(buffers[b].data(),buffers[b].size());fs[b].open(spillname(b),ios::binary|ios::trunc);req(bool(fs[b]),"spill open");}
 uint64_t raw=0,inner=0,exterior=0;
 for(int i=0;i<(int)ks.size();i++){
  raw+=links(ks[i],[&](Key t,int v){
   if(inside.contains(t)){inner++;return;}
   I term=I(v)*q[i];req(term>=-I(U)*QMAX&&term<=I(U)*QMAX,"term guard");
   int b=hashkey(t)&63;Record a{t.u,t.d,int64_t(term)};
   fs[b].write((char*)&a,sizeof(a));counts[b]++;exterior++;
   req(counts[b]<=BMAX&&exterior<=EXTERIOR_EXPECT,"spill raw cap");
  });
  if(i==255){double sec=elapsed();cout<<"SPILL PREVIEW 256 source sec "<<sec<<" forecast "<<sec*ks.size()/256.<<endl;req(sec*ks.size()/256.<900,"spill throughput forecast");}
  if((i+1)%4096==0)cout<<"SPILL progress "<<i+1<<" raw "<<raw<<" interior "<<inner<<" exterior "<<exterior<<" elapsed "<<elapsed()<<endl;
 }
 req(raw==RAW_EXPECT&&inner==INNER_EXPECT&&exterior==EXTERIOR_EXPECT&&raw-inner==exterior,"all frozen parent graph visits");
 for(int b=0;b<64;b++){fs[b].flush();req(bool(fs[b]),"spill flush");fs[b].close();req(!fs[b].fail(),"spill close");}
 array<string,64> rawsha;ofstream sp("spill.tsv");sp<<"bucket\tcount\tbytes\tsha256\n";
 uint64_t bytes=0;for(int b=0;b<64;b++){string path=spillname(b);uint64_t len=filesystem::file_size(path);req(len==counts[b]*24,"spill file count");bytes+=len;rawsha[b]=hash_file(path);sp<<b<<'\t'<<counts[b]<<'\t'<<len<<'\t'<<rawsha[b]<<'\n';}
 sp.flush();req(bool(sp)&&bytes==2762379504ULL,"full exact spill bytes");sp.close();req(!sp.fail(),"spill manifest close");
 cout<<"SPILL DONE raw "<<raw<<" interior "<<inner<<" exterior "<<exterior<<" bytes "<<bytes<<" elapsed "<<elapsed()<<endl;
 // Free buffers before processing; aggregate sorted record vector, check exact raw digest again.
 for(auto &b:buffers){vector<char>().swap(b);}
 priority_queue<Ranked,vector<Ranked>,Better> heap;uint64_t allkeys=0,allnz=0,processed=0;I allR2=0;
 ofstream report("buckets.tsv");report<<"bucket\traw_count\tunique_keys\tnonzero\tr2\traw_sha\taggregate_sha\n";
 for(int b=0;b<64;b++){
  double bt=elapsed();string path=spillname(b);
  auto rec=load<Record>(path,BMAX);req(rec.size()==counts[b]&&hash_bytes(rec.data(),rec.size()*sizeof(Record))==rawsha[b],"raw file exact hash recheck");
  sort(rec.begin(),rec.end(),[](const Record&a,const Record&z){return tie(a.u,a.d)<tie(z.u,z.d);});
  uint64_t unique=0,nz=0;I r2=0;
  EVP_MD_CTX* actx=EVP_MD_CTX_new();req(actx&&EVP_DigestInit_ex(actx,EVP_sha256(),nullptr)==1,"aggregate hash init");
  for(size_t i=0;i<rec.size();){
   Key k{rec[i].u,rec[i].d};check(k);req(!inside.contains(k)&&(hashkey(k)&63)==unsigned(b),"exterior bucket membership");
   I r=0;size_t j=i;
   while(j<rec.size()&&rec[j].u==k.u&&rec[j].d==k.d){req(rec[j].r>=-I(U)*QMAX&&rec[j].r<=I(U)*QMAX&&rec[j].r!=0,"raw signed term");r+=I(rec[j].r);j++;}
   req(r>=-I(BASE)*U*QMAX&&r<=I(BASE)*U*QMAX&&j-i<=BASE,"aggregate signed bound");
   int64_t rv=int64_t(r);Record agg{k.u,k.d,rv};req(EVP_DigestUpdate(actx,&agg,sizeof(agg))==1,"aggregate hash record");unique++;
   I den=I(diag(k))*N-H;req(den>0&&U128(den)<(U128(1)<<112),"rank denominator");
   if(rv){nz++;I term=I(rv)*rv;req(r2<=I((U128(1)<<127)-1)-term,"r2 guard");r2+=term;
    Ranked a{k,rv,den};if(heap.size()<SELECT+1)heap.push(a);else if(Better{}(a,heap.top())){heap.pop();heap.push(a);}
   }
   i=j;
  }
  string aggsha=hex_digest(actx);EVP_MD_CTX_free(actx);
  processed+=rec.size();allkeys+=unique;allnz+=nz;req(allR2<=I((U128(1)<<127)-1)-r2,"total r2 guard");allR2+=r2;
  ostringstream row;row<<b<<'\t'<<rec.size()<<'\t'<<unique<<'\t'<<nz<<'\t'<<ds(r2)<<'\t'<<rawsha[b]<<'\t'<<aggsha<<'\n';
  // Preserve receipt durably before deleting the raw spill; exact file re-read guard.
  string receipt="bucket-"+to_string(b)+"-receipt.tsv";{ofstream f(receipt);f<<row.str();f.flush();req(bool(f),"bucket receipt flush");f.close();req(!f.fail(),"bucket receipt close");}
  {ifstream f(receipt);string line;getline(f,line);req(line+"\n"==row.str(),"bucket receipt reread");}
  report<<row.str();report.flush();req(bool(report),"bucket cumulative receipt");
  req(filesystem::remove(path),"delete verified spill only");
  double sec=elapsed()-bt;cout<<"BUCKET "<<b<<" raw "<<rec.size()<<" keys "<<unique<<" nonzero "<<nz<<" sec "<<sec<<" aggregate_sha "<<aggsha<<endl;
  if(b==0)req(sec*64<1500,"bucket processing throughput forecast");
 }
 req(processed==EXTERIOR_EXPECT&&allkeys<=processed&&allnz<=allkeys,"complete exterior records");
 vector<Ranked>ranked;while(!heap.empty()){ranked.push_back(heap.top());heap.pop();}sort(ranked.begin(),ranked.end(),Better{});
 req(ranked.size()==min<uint64_t>(allnz,SELECT+1),"complete global ranking");
 ofstream f("ranked.tsv");req(bool(f),"rank output");vector<Key>out=ks;size_t n=min<size_t>(ranked.size(),SELECT);
 for(size_t i=0;i<ranked.size();i++){auto a=ranked[i];f<<i<<'\t'<<a.k.u<<'\t'<<a.k.d<<'\t'<<a.r<<'\t'<<ds(a.den)<<'\t'<<(i<n?"keep":"first_excluded")<<'\n';if(i<n)out.push_back(a.k);}
 req(out.size()==BASE+n&&out.size()<=MCAP,"fixed union size");writekeys("deep-masks.tsv",out);
 cout<<"SELECT DONE raw "<<raw<<" internal "<<inner<<" exterior "<<processed<<" total_keys "<<allkeys<<" nonzero "<<allnz<<" r2 "<<ds(allR2)<<" selected "<<n<<" elapsed "<<elapsed()<<endl;
}
int main(int argc,char**argv){
 try{req(argc==2,"mode");init();string a=argv[1];
 if(a=="select"){auto ks=readkeys("parent-masks.tsv");streamselect(ks,readq("parent-q.txt",ks.size()));}
 else if(a=="deep"){auto ks=readkeys("deep-masks.tsv"),old=readkeys("parent-masks.tsv");req(ks.size()>=old.size()&&equal(old.begin(),old.end(),ks.begin()),"fixed parent prefix");build(ks,"deep");}
 else if(a=="deep-score"){auto ks=readkeys("deep-masks.tsv");score(ks,readq("deep-q.txt",ks.size()),"deep",true);}
 else throw runtime_error("mode");
 return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}
}
