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
const size_t OFF=1950974, END=8188064, RB=6237090;
J getJ(const cpp_int& x){
 cpp_int a=x>=0?x:-x;assert(mpz_sizeinbase(a.get_mpz_t(),2)<=65);uint64_t v[2]={0,0};size_t k=0;
 mpz_export(v,&k,-1,sizeof(uint64_t),0,0,a.get_mpz_t());assert(k<=2);W y=(W(v[1])<<64)|v[0];return x<0?-J(y):J(y);
}
struct HashJ{
 SHA256_CTX ctx;string buf;HashJ(){SHA256_Init(&ctx);buf.reserve(1<<20);buf="[";}
 void update(J x,bool first){if(!first)buf.push_back(',');buf.push_back('"');buf+=bigSigned(x).get_str();buf.push_back('"');if(buf.size()>=(1<<20)){SHA256_Update(&ctx,buf.data(),buf.size());buf.clear();}}
 string finish(){buf.push_back(']');SHA256_Update(&ctx,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&ctx);static const char* digits="0123456789abcdef";string s;for(auto x:h){s.push_back(digits[x>>4]);s.push_back(digits[x&15]);}return s;}
};
void preflight(){
 array<uint64_t,7> rows{},exp{};en(6,[&](Row r){rows[r.r]++;exp[r.r]+=r.w;});
 uint64_t n=0,e=0,stream=0;for(int k=0;k<=6;k++){n+=rows[k];e+=exp[k];if(k>=4)stream+=rows[k];}assert(n==30018404&&e==960269310&&rows[5]==RB&&rows[0]+rows[1]+rows[2]+rows[3]+rows[4]==OFF);
 uint64_t mem=(1ull<<26)*12+n*sizeof(Row)+2*n*sizeof(I)+2*END*sizeof(I)+RB*sizeof(J)+256*1024*1024;
 assert(mem<=uint64_t(3.5*1024*1024*1024));
 ofstream o("preflight.json");o<<"{\"M6Rows\":"<<n<<",\"M6Expanded\":"<<e<<",\"rank5Rows\":"<<rows[5]<<",\"rank4to6Rows\":"<<stream<<",\"conservativeBytes\":"<<mem<<",\"ranks\":[";
 for(int k=0;k<=6;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<rows[k]<<",\"expanded\":"<<exp[k]<<"}";}o<<"]}\n";
}
J BAt(const Basis& b,const vector<J>& B,int m,K t){U i=b.get(m,t);assert(i>=OFF&&i<END);return B[i-OFF];}
J ABval(const Basis& b,const vector<J>& B,Row r){
 J v=0;int m=r.m,k=r.r;K t=r.t;
 if(k==5){v=-J(16)*BAt(b,B,m,t);for(int j:sym[m].hop)v-=J(4)*BAt(b,B,j,t);}
 if(k==4)for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*BAt(b,B,m,t+(1ull<<(3*h)));}
 if(k==6)for(int h=0;h<16;h++){int n=(t>>(3*h))&7,s=(m&(1<<h))?3:-3;if(n)v-=J(s)*n*BAt(b,B,m,t-(1ull<<(3*h)));}
 return v;
}
J ADelta7(const unordered_map<K,I>& d,Row r){
 assert(r.r==6);J v=0;
 for(int h=0;h<16;h++){K t=r.t+(1ull<<(3*h));auto it=d.find(key(r.m,t));if(it!=d.end()){int s=(r.m&(1<<h))?3:-3;v-=J(s)*it->second;}}
 return v;
}
void exact(){
 Basis b(6);
 string p=getenv("AP16_PARENT_DIR")?getenv("AP16_PARENT_DIR"):"/tmp/ap16_center_m5";
 string c=getenv("AP16_CONTROL_DIR")?getenv("AP16_CONTROL_DIR"):"/tmp/ap16_m5_residual";
 string s=getenv("AP16_SPARSE_DIR")?getenv("AP16_SPARSE_DIR"):"/tmp/ap16_m6_selected";
 auto q=readq(p+"/q5.json"),base=readq(c+"/bank6.json");assert(q.size()==END&&base.size()==b.n);
 I maxbase=0;for(size_t i=0;i<base.size();i++){assert((i<q.size())==(b.rows[i].r<=5));I x=i<q.size()?q[i]:0;assert(abs(x)<=1000000000000LL&&abs(base[i])<=190000000000000LL);base[i]=checked(-J(32204)*x-J(1086)*base[i]);maxbase=max(maxbase,abs(base[i]));}vector<I>().swap(q);
 auto delta=readq(s+"/delta.json");assert(delta.size()==65536);unordered_map<K,I> d7;d7.reserve(131072);
 ifstream sel(s+"/selection.tsv");string line;getline(sel,line);size_t z=0;for(;getline(sel,line);z++){size_t i=line.find('\t');assert(i!=string::npos&&z<delta.size());K k=stoull(line.substr(0,i));K t=k&((1ull<<48)-1);int r=0;for(int h=0;h<16;h++)r+=(t>>(3*h))&7;assert(r==7);assert(d7.emplace(k,delta[z]).second);}assert(z==65536);I maxdelta=0;for(I d:delta)maxdelta=max(maxdelta,abs(d));vector<I>().swap(delta);
 cpp_int N,M,S;ifstream pin("parent-exact.txt");pin>>N>>M>>S;assert(pin&&N>0&&S>0&&M<0);
 cpp_int ceilE=(-M+N-1)/N;assert(ceilE==91);
 J bound=J(maxbase)*(204+91)+1;assert(bound<(J(1)<<65)&&bound*204<(J(1)<<73));assert(J(maxbase)*204<(J(1)<<72)&&J(maxdelta)*48<(J(1)<<72));
 cerr<<"signed128 prelock maxAbsBase "<<maxbase<<" maxAbsDelta7 "<<maxdelta<<" Bbound "<<bigSigned(bound)<<" ABbound "<<bigSigned(bound*204)<<"\n";
 vector<J> B(RB);HashJ bh;J maxB=0;cpp_int rawRank5=0,roundErr=0,roundNorm=0,g1gen=0,g2gen=0,h1gen=0,N2=2*N;uint64_t nz=0;
 for(size_t i=OFF;i<END;i++){
   Row r=b.rows[i];assert(r.r==5);J a=aval(b,base,r);cpp_int q0(base[i]),aa=bigSigned(a);
   cpp_int t=N*aa-M*q0,u=t>=0?t:-t;cpp_int v=(2*u+N)/N2;if(t<0)v=-v;
   J bj=getJ(v);assert((bj<0?-bj:bj)<=bound);B[i-OFF]=bj;maxB=max(maxB,bj<0?-bj:bj);if(bj)nz++;
   cpp_int err=N*v-t,ae=err>=0?err:-err;assert(2*ae<=N);
   uint64_t f=tf(r.t);assert(fac[8]%f==0);cpp_int w=cpp_int(uint64_t(r.w)*(fac[8]/f));
   rawRank5+=w*t*t;roundErr+=w*err*err;roundNorm+=w;g1gen+=w*q0*v;g2gen+=w*v*v;h1gen+=w*v*aa;
   bh.update(bj,i==OFF);
 }
 string Bsha=bh.finish();assert(4*roundErr<=N*N*roundNorm&&rawRank5<=N*N*S-N*M*M);cerr<<"full rank5 B frozen "<<RB<<" nonzero "<<nz<<" SHA "<<Bsha<<"\n";
 // Full stream through rank4–6, literal AB and exact overlap, no larger matrix.
 array<array<cpp_int,7>,7> sums{};array<uint64_t,7> counts{},expanded{};J maxAB=0;HashJ ah;bool first=true;
 for(size_t i=OFF-1560534;i<b.n;i++){
   Row r=b.rows[i];int k=r.r;assert(k>=4&&k<=6);
   J x=base[i],bv=k==5?B[i-OFF]:0,ab=ABval(b,B,r),a=aval(b,base,r);if(k==6)a+=ADelta7(d7,r);
   assert((ab<0?-ab:ab)<=bound*204);maxAB=max(maxAB,ab<0?-ab:ab);
   uint64_t f=tf(r.t);assert(fac[8]%f==0);cpp_int w=cpp_int(uint64_t(r.w)*(fac[8]/f)),xx=bigSigned(x),bb=bigSigned(bv),u=bigSigned(ab),v=bigSigned(a);
   if(bv){sums[k][0]+=w*xx*bb;sums[k][1]+=w*bb*bb;sums[k][2]+=w*bb*v;sums[k][3]+=w*bb*u;}
   sums[k][4]+=w*v*u;sums[k][5]+=w*u*u;sums[k][6]+=w*xx*u;
   counts[k]++;expanded[k]+=r.w;ah.update(ab,first);first=false;
 }
 string ABsha=ah.finish();array<cpp_int,7> total{};ofstream o("moments.json");o<<"{\"Bsha\":\""<<Bsha<<"\",\"ABsha\":\""<<ABsha<<"\",\"maxB\":\""<<bigSigned(maxB)<<"\",\"maxAB\":\""<<bigSigned(maxAB)<<"\",\"Bnonzero\":"<<nz<<",\"rawRank5ResidualWeight\":\""<<rawRank5<<"\",\"totalParentResidualWeight\":\""<<N*N*S-N*M*M<<"\",\"roundingErrorWeight\":\""<<roundErr<<"\",\"roundingWeight\":\""<<roundNorm<<"\",\"ranks\":[";
 for(int k=4;k<=6;k++){if(k>4)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<counts[k]<<",\"expanded\":"<<expanded[k]<<",\"moments\":[";for(int j=0;j<7;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";total[j]+=sums[k][j];}o<<"]}";}
 o<<"],\"moments\":[";for(int j=0;j<7;j++){if(j)o<<",";o<<"\""<<total[j]<<"\"";}o<<"]}\n";
 assert(total[0]==g1gen&&total[1]==g2gen&&total[2]==h1gen&&total[2]==total[6]&&counts[4]==1560534&&counts[5]==RB&&counts[6]==21830340);
 cerr<<"full AB complete ranks4–6 rows "<<counts[4]+counts[5]+counts[6]<<"\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=8;j++)fac[j]=fac[j-1]*j;if(string(argv[1])=="preflight")preflight();else if(string(argv[1])=="exact")exact();else return 2;}
