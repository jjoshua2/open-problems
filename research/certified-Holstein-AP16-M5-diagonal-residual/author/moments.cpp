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
uint64_t fac[8];
cpp_int facG[8];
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
I apply(const Basis& b,const vector<I>& x,Row r) {
 int k=r.r;I q=k<=b.M?x[b.get(r.m,r.t)]:0,v=(4*k-36)*q;
 if(k<=b.M)for(int j:sym[r.m].hop)v-=4*x[b.get(j,r.t)];
 for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)v-=I(s)*n*x[b.get(r.m,r.t-d)];if(k<b.M)v-=I(s)*x[b.get(r.m,r.t+d)];}
 return v;
}
void preflight(){
 array<uint64_t,8> rows{},expanded{};en(7,[&](Row r){rows[r.r]++;expanded[r.r]+=r.w;});
 uint64_t n5=0,n6=0,n7=0,e5=0,e6=0,e7=0;for(int k=0;k<=7;k++){n7+=rows[k];e7+=expanded[k];if(k<=6){n6+=rows[k];e6+=expanded[k];}if(k<=5){n5+=rows[k];e5+=expanded[k];}}
 uint64_t a=12870,b=12870,c=12870;for(int j=1;j<=16;j++){a=a*(5+j)/j;b=b*(6+j)/j;c=c*(7+j)/j;}assert(a==e5&&b==e6&&c==e7&&n5==8188064&&n6==30018404);
 // M6 compact key table and row coordinates, Aq/B vectors and q5 prefix, extra read vector capacities + 256MiB.
 uint64_t mem=(1ull<<26)*12+n6*sizeof(Row)+2*n6*sizeof(I)+n5*sizeof(I)+2*n6*sizeof(I)+256*1024*1024;
 assert(mem<=uint64_t(3.5*1024*1024*1024)&&n6<UINT32_MAX);
 ofstream o("preflight.json");o<<"{\"M5Rows\":"<<n5<<",\"M6Rows\":"<<n6<<",\"M7Rows\":"<<n7<<",\"M5Expanded\":"<<e5<<",\"M6Expanded\":"<<e6<<",\"M7Expanded\":"<<e7<<",\"conservativeBytes\":"<<mem<<",\"ranks\":[";
 for(int k=0;k<=7;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<rows[k]<<",\"expanded\":"<<expanded[k]<<"}";}o<<"]}\n";
}
void exact(){
 Basis z(6);
 string parent=getenv("AP16_PARENT_DIR")?getenv("AP16_PARENT_DIR"):"/tmp/ap16_center_m5";
 string control=getenv("AP16_CONTROL_DIR")?getenv("AP16_CONTROL_DIR"):"/tmp/ap16_m5_residual";
 auto q=readq(parent+"/q5.json"),aq=readq(control+"/bank6.json");assert(q.size()==8188064&&aq.size()==z.n);
 for(I x:q)assert(abs(x)<=1000000000000LL);
 for(I x:aq)assert(abs(x)<=190000000000000LL);
 vector<I> B(z.n);array<int,7> f{};
 for(int r=0;r<=6;r++){int d=54+4*r;f[r]=(2*64*54+d)/(2*d);assert(f[r]>0&&f[r]<=64);}
 StreamHash bh;I maxB=0;
 for(size_t i=0;i<z.n;i++){
  Row r=z.rows[i];assert((i<q.size())==(r.r<=5));
  I x=i<q.size()?q[i]:0;I R=aq[i]+90*x;assert(abs(R)<=280000000000000LL);
  I v=R*f[r.r];assert(abs(v)<=17920000000000000LL);B[i]=v;maxB=max(maxB,abs(v));bh.update(v,i==0);
 }
 z.releaseRows();string bsha=bh.finish();cerr<<"B frozen "<<B.size()<<" rows SHA "<<bsha<<"\n";
 array<array<cpp_int,10>,8> sums{};array<uint64_t,8> count{},expanded{};
 StreamHash bank;bool first=true;I maxAB=0;
 en(7,[&](Row r){
   int k=r.r;U i=k<=6?z.get(r.m,r.t):0;I x=k<=5?q[i]:0,v=k<=6?aq[i]:0,b=k<=6?B[i]:0,u=apply(z,B,r);
   assert(abs(u)<=3530240000000000000LL);maxAB=max(maxAB,abs(u));
   uint64_t fct=tf(r.t);assert(fac[7]%fct==0);cpp_int w=cpp_int(fac[7]/fct)*r.w;
   // Gram qq,qB,BB; A moments qAq,qAB,BAB; A² moments Aq²,AqAB,AB²; cross BAq.
   if(x){sums[k][0]+=w*x*x;sums[k][1]+=w*x*b;sums[k][3]+=w*x*v;sums[k][4]+=w*x*u;}
   if(b){sums[k][2]+=w*b*b;sums[k][5]+=w*b*u;sums[k][9]+=w*b*v;}
   if(v){sums[k][6]+=w*v*v;sums[k][7]+=w*v*u;}
   sums[k][8]+=w*u*u;
   count[k]++;expanded[k]+=r.w;bank.update(u,first);first=false;
 });
 string absha=bank.finish();
 array<cpp_int,10> total{};uint64_t cnt=0,exp=0;
 ofstream o("moments.json");o<<"{\"factors\":[";
 for(int k=0;k<=6;k++){if(k)o<<",";o<<f[k];}
 o<<"],\"Bsha\":\""<<bsha<<"\",\"ABsha\":\""<<absha<<"\",\"maxB\":"<<maxB<<",\"maxAB\":"<<maxAB<<",\"ranks\":[";
 for(int k=0;k<=7;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<count[k]<<",\"expanded\":"<<expanded[k]<<",\"moments\":[";for(int j=0;j<10;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";total[j]+=sums[k][j];}o<<"]}";cnt+=count[k];exp+=expanded[k];}
 o<<"],\"totalRows\":"<<cnt<<",\"expanded\":"<<exp<<",\"moments\":[";for(int j=0;j<10;j++){if(j)o<<",";o<<"\""<<total[j]<<"\"";}o<<"]}\n";
 assert(total[4]==total[9]);for(int j=0;j<10;j++){if(j==8)assert(sums[7][j]>0);else assert(sums[7][j]==0);}
 cerr<<"full M7 complete rows "<<cnt<<" expanded "<<exp<<"\n";
}
int main(int argc,char**argv){
 assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=7;j++)fac[j]=fac[j-1]*j;
 if(string(argv[1])=="preflight")preflight();else if(string(argv[1])=="exact")exact();else return 2;
}
