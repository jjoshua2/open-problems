#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/evp.h>
#include <sys/resource.h>
using namespace std; using I=__int128_t; using U128=__uint128_t; 
constexpr int L=6,V=36,P=18,U=4;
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

const string donor="/workspace/scratch/11ceae138d77/p36_deeper_ci/deep";
constexpr uint64_t EXPECT_NNZ=16217514,EXPECT_DIRECT=15919034,EXPECT_RAW=949854514;
CSR readcsr(string prefix){return {load<int32_t>(prefix+"-ptr.bin",MCAP+1),load<int32_t>(prefix+"-ind.bin",EXPECT_NNZ),load<int16_t>(prefix+"-val.bin",EXPECT_NNZ)};}
void validate(CSR const&A,vector<Key>const&ks,int coupling){
 req(A.ptr.size()==ks.size()+1&&A.ind.size()==EXPECT_NNZ&&A.val.size()==EXPECT_NNZ&&A.ptr.front()==0&&A.ptr.back()==int(EXPECT_NNZ),"CSR exact shape");
 uint64_t n=0,maxrow=0;for(int i=0;i<int(ks.size());i++){
  req(A.ptr[i]>=0&&A.ptr[i]<A.ptr[i+1]&&A.ptr[i+1]<=int(EXPECT_NNZ),"CSR ptr");
  maxrow=max(maxrow,uint64_t(A.ptr[i+1]-A.ptr[i]));int dc=0,prev=-1;
  for(int p=A.ptr[i];p<A.ptr[i+1];p++){
   int j=A.ind[p],v=A.val[p];req(j>prev&&j<int(ks.size()),"row sorted distinct");prev=j;
   if(j==i){req(v==diag(ks[i])-324*(U-coupling),"literal diag");dc++;continue;}
   req(abs(v)==coupling,"physical offdiag");
   auto b=A.ind.begin()+A.ptr[j],e=A.ind.begin()+A.ptr[j+1],it=lower_bound(b,e,i);
   req(it!=e&&*it==i&&A.val[it-A.ind.begin()]==v,"reverse symmetry");n++;
  }req(dc==1,"diagonal count");
 }req(n==EXPECT_DIRECT&&maxrow==1641,"literal directed and maxrow census");
 cout<<"CSR validated coupling "<<coupling<<" rows "<<ks.size()<<" nnz "<<A.ind.size()<<" directed "<<n<<" maxrow "<<maxrow<<endl;
}
void transform(vector<Key>const&ks){
 auto A=readcsr(donor);validate(A,ks,2);
 for(int i=0;i<int(ks.size());i++)for(int p=A.ptr[i];p<A.ptr[i+1];p++){int x=A.val[p];A.val[p]=A.ind[p]==i?x+648:2*x;}
 validate(A,ks,4);
 save("transfer-ptr.bin",A.ptr);save("transfer-ind.bin",A.ind);save("transfer-val.bin",A.val);
 cout<<"TRANSFORM DONE elapsed "<<elapsed()<<endl;
}
void score(vector<Key>const&ks){
 auto q=readq("transfer-q.txt",ks.size());auto A=readcsr("transfer");validate(A,ks,4);
 unordered_map<Key,int,Hash> idx;idx.reserve(ks.size()*2);for(int i=0;i<int(ks.size());i++)req(idx.emplace(ks[i],i).second,"index distinct");
 I N=0,H=0,Hdirect=0;uint64_t raw=0,kept=0,und=0;
 for(int i=0;i<int(ks.size());i++){
  N+=I(q[i])*q[i];Hdirect+=I(diag(ks[i]))*q[i]*q[i];
  for(int p=A.ptr[i];p<A.ptr[i+1];p++){int j=A.ind[p];req(abs(A.val[p])<=6480,"bounded CSR entry");H+=I(A.val[p])*q[i]*q[j];}
  raw+=links(ks[i],[&](Key t,int v){auto f=idx.find(t);if(f==idx.end())return;int j=f->second;kept++;if(j>i){und++;Hdirect+=I(2*v)*q[i]*q[j];}});
 }
 req(N>0&&raw==EXPECT_RAW&&kept==EXPECT_DIRECT&&2*und==kept&&H==Hdirect,"full physical exact equality");
 ofstream f("transfer-moments.tsv");f<<ds(N)<<'\t'<<ds(H)<<'\n';req(bool(f),"moments write");
 cout<<"EXACT full raw "<<raw<<" directed "<<kept<<" undirected "<<und<<" N "<<ds(N)<<" H36 "<<ds(H)<<" elapsed "<<elapsed()<<endl;
}
int main(int argc,char**argv){try{req(argc==2,"mode");init();auto ks=readkeys(donor+"-masks.tsv");req(ks.size()==MCAP,"fixed exact support shape");auto c=core();req(equal(c.begin(),c.end(),ks.begin()),"complete Fermi core prefix");string mode=argv[1];if(mode=="transform")transform(ks);else if(mode=="score")score(ks);else req(false,"unknown mode");return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}}
