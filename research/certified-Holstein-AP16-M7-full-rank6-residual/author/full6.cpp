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
#include <chrono>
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
J BAt(const Basis& b,const vector<I>& B,int m,K t){U i=b.get(m,t);assert(i>=OFF&&i<END);return B[i-OFF];}
J ABval(const Basis& b,const vector<I>& B,Row r){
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
const uint64_t TUP7=170544,SLOTS=75039360,K7=68596440;
K to4(K t){K x=0;for(int h=0;h<16;h++)x|=((t>>(3*h))&7ull)<<(4*h);return x;}
K to3(K t){K x=0;for(int h=0;h<16;h++){K n=(t>>(4*h))&15ull;assert(n<=7);x|=n<<(3*h);}return x;}
K transform4(K t,const Perm&p){K x=0;for(int h=0;h<16;h++)x|=((t>>(4*h))&15ull)<<(4*p.p[h]);return x;}
struct Key80{K t;uint16_t m;bool operator==(const Key80&x)const{return t==x.t&&m==x.m;}};
struct H80{size_t operator()(const Key80&x)const{return CompactMap::hash(x.t^CompactMap::hash(x.m));}};
Key80 key4(int m,K t){K x=UINT64_MAX;for(auto&p:sym[m].perms)x=min(x,transform4(t,p));return {x,(uint16_t)sym[m].rep};}
int rank4(K t){int s=0;for(int h=0;h<16;h++)s+=(t>>(4*h))&15;return s;}
uint64_t weight4(Key80 r){K seen[32];int len=0;for(auto&p:sym[r.m].perms){K a=transform4(r.t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}uint64_t f=1;for(int h=0;h<16;h++)f*=fac[(r.t>>(4*h))&15];assert(fac[8]%f==0);return uint64_t(len)*sym[r.m].sz*(fac[8]/f);}
template<class F>void tuples3(int rank,F func){
 auto rec=[&](auto self,int pos,int n,K t)->void{if(pos==15){func(t|((K)n<<45));return;}for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)));};rec(rec,0,rank,0);
}
template<class F>void tuples4(int rank,F func){
 auto rec=[&](auto self,int pos,int n,K t)->void{if(pos==15){func(t|((K)n<<60));return;}for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(4*pos)));};rec(rec,0,rank,0);
}
template<class F>void enrank3(int rank,F func){tuples3(rank,[&](K t){for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)rank,(uint8_t)w});}});}
template<class F>void enrank8(F func){tuples4(8,[&](K t){for(int m:reps){if(key4(m,t).t!=t)continue;Key80 r{t,(uint16_t)m};func(r);}});}
struct Direct7{
 CompactMap ordinal;array<int,65536> repIndex;vector<I> val;vector<uint8_t> filled;
 Direct7():ordinal(1ull<<19),val(SLOTS),filled((SLOTS+7)/8){repIndex.fill(-1);assert(reps.size()==440);for(size_t i=0;i<reps.size();i++)repIndex[reps[i]]=i;U j=0;tuples3(7,[&](K t){ordinal.put(t,j++);});assert(j==TUP7);}
 size_t slot(int m,K t)const{int r=sym[m].rep;assert(repIndex[r]>=0);K ct=canon(m,t);U j=ordinal.get(ct);assert(j<TUP7);return size_t(repIndex[r])*TUP7+j;}
 void put(int m,K t,I x){size_t i=slot(m,t);assert(!(filled[i>>3]&(1u<<(i&7))));val[i]=x;filled[i>>3]|=1u<<(i&7);}
 I get(int m,K t)const{size_t i=slot(m,t);assert(filled[i>>3]&(1u<<(i&7)));return val[i];}
};
void preflight6(){
 auto t0=chrono::steady_clock::now();array<uint64_t,8> rows{},exp{};en(7,[&](Row r){rows[r.r]++;exp[r.r]+=r.w;});
 assert(rows[5]==RB&&rows[6]==21830340&&rows[7]==K7&&exp[7]==2194901280ULL);
 uint64_t build=(1ull<<26)*12+30018404ULL*16+2*30018404ULL*8+2*8188064ULL*8+RB*8+(RB+21830340ULL)*8+256*1024*1024;
 uint64_t steady=(1ull<<26)*12+2*30018404ULL*8+SLOTS*8+(SLOTS+7)/8+(1ull<<19)*12+RB*8+(RB+21830340ULL)*8+21830340ULL*8+21830340ULL*16+384*1024*1024;
 uint64_t mem=max(build,steady);assert(mem<=uint64_t(3.5*1024*1024*1024));
 double secs=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
 ofstream o("preflight.json");o<<"{\"rank5Rows\":"<<rows[5]<<",\"rank6Rows\":"<<rows[6]<<",\"rank7Rows\":"<<rows[7]<<",\"rank5Expanded\":"<<exp[5]<<",\"rank6Expanded\":"<<exp[6]<<",\"rank7Expanded\":"<<exp[7]<<",\"directSlots\":"<<SLOTS<<",\"conservativeBytes\":"<<mem<<",\"censusSeconds\":"<<setprecision(12)<<secs<<"}\n";
}
I deltaAt4(int m,K t,const unordered_map<K,I>&d){auto it=d.find(key(m,to3(t)));return it==d.end()?0:it->second;}
I deltaA(Key80 r,int rank,const unordered_map<K,I>&d){
 J v=0;int m=r.m;K t=r.t;
 if(rank==7){v=-J(8)*deltaAt4(m,t,d);for(int j:sym[m].hop)v-=J(4)*deltaAt4(j,t,d);}
 if(rank==6)for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*deltaAt4(m,t+(1ull<<(4*h)),d);}
 if(rank==8)for(int h=0;h<16;h++){int n=(t>>(4*h))&15,s=(m&(1<<h))?3:-3;if(n)v-=J(s)*n*deltaAt4(m,t-(1ull<<(4*h)),d);}
 return checked(v);
}
I lookupSparse(const unordered_map<K,I>&d,K k){auto it=d.find(k);return it==d.end()?0:it->second;}
J AB7_3(const Direct7& B,Row r){
 int m=r.m,k=r.r;K t=r.t;J v=0;
 if(k==6)for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*B.get(m,t+(1ull<<(3*h)));}
 if(k==7){v=-J(8)*B.get(m,t);for(int j:sym[m].hop)v-=J(4)*B.get(j,t);}
 return v;
}
J AB7_8(const Direct7&B,Key80 r){
 // One nibble→3-bit conversion per rank8 row; occupancy8 only case has one downward target.
 K t=r.t,t3=0;int special=-1;
 for(int h=0;h<16;h++){K n=(t>>(4*h))&15ull;if(n==8){special=h;t3|=7ull<<(3*h);}else t3|=n<<(3*h);}
 if(special>=0){int s=(r.m&(1<<special))?3:-3;return -J(s)*8*B.get(r.m,t3);}
 J v=0;for(int h=0;h<16;h++){int n=(t>>(4*h))&15,s=(r.m&(1<<h))?3:-3;if(n)v-=J(s)*n*B.get(r.m,t3-(1ull<<(3*h)));}return v;
}
void exact6(){
 const I D=65536,k5=-1177,k7=-947;Basis b(6);
 string p=getenv("AP16_PARENT_DIR")?getenv("AP16_PARENT_DIR"):"/tmp/ap16_center_m5";
 string c=getenv("AP16_CONTROL_DIR")?getenv("AP16_CONTROL_DIR"):"/tmp/ap16_m5_residual";
 string s=getenv("AP16_SPARSE_DIR")?getenv("AP16_SPARSE_DIR"):"/tmp/ap16_m6_selected";
 auto q=readq(p+"/q5.json"),base=readq(c+"/bank6.json");assert(q.size()==END&&base.size()==b.n);
 I maxbase=0;for(size_t i=0;i<base.size();i++){assert((i<q.size())==(b.rows[i].r<=5));I x=i<q.size()?q[i]:0;assert(abs(x)<=1000000000000LL&&abs(base[i])<=190000000000000LL);base[i]=checked(-J(32204)*x-J(1086)*base[i]);maxbase=max(maxbase,abs(base[i]));}vector<I>().swap(q);
 auto d=readq(s+"/delta.json");assert(d.size()==65536);unordered_map<K,I>d7;d7.reserve(131072);ifstream sel(s+"/selection.tsv");string line;getline(sel,line);size_t z=0;
 for(;getline(sel,line);z++){size_t i=line.find('\t');assert(i!=string::npos&&z<d.size());K k=stoull(line.substr(0,i));assert(d7.emplace(k,d[z]).second);}assert(z==65536);I maxd=0;for(I v:d)maxd=max(maxd,abs(v));vector<I>().swap(d);
 cpp_int N0,M0,S0,N,M,S,target7,N2p,M2p,S2p,target6;array<cpp_int,3> expectAD2;array<uint64_t,3> expectRows;string expectB5,expectAB5,expectB7;array<array<cpp_int,7>,2> expect7mom;
 ifstream pin("parent-exact.txt");pin>>N0>>M0>>S0>>N>>M>>S>>target7>>expectB5>>expectAB5;for(int j=0;j<3;j++)pin>>expectRows[j]>>expectAD2[j];pin>>N2p>>M2p>>S2p>>target6>>expectB7;for(int k=0;k<2;k++)for(int j=0;j<7;j++)pin>>expect7mom[k][j];assert(pin&&N0>0&&N>0&&M<0&&N2p>0&&M2p<0);
 cpp_int ceilE=(-M+N-1)/N;assert(ceilE<=91);
 J b7bound=J(maxbase)*21+J(maxd)*(72+91)+1;assert(b7bound<(J(1)<<61));assert(b7bound*204<(J(1)<<69));
 J qbound=J(D)*maxbase+J(1177)*((J(1)<<65)-1)+J(D)*maxd;assert(qbound*204<(J(1)<<85));
 cerr<<"arith guard B7 bound "<<bigSigned(b7bound)<<" AB7 bound "<<bigSigned(b7bound*204)<<" Q/AQ bound "<<bigSigned(qbound*204)<<"\n";
 // Reproduce immutable B5 exact nearest rational and AB5 complete canonical hash.
 vector<I>B5(RB);HashJ bh;cpp_int N02=2*N0;
 for(size_t i=OFF;i<END;i++){Row r=b.rows[i];assert(r.r==5);J a=aval(b,base,r);cpp_int t=N0*bigSigned(a)-M0*base[i],u=t>=0?t:-t;cpp_int v=(2*u+N0)/N02;if(t<0)v=-v;J bj=getJ(v);assert(bj>=-J(INT64_MAX)&&bj<=J(INT64_MAX));B5[i-OFF]=(I)bj;cpp_int err=N0*v-t,ae=err>=0?err:-err;assert(2*ae<=N0);bh.update(bj,i==OFF);}
 string B5sha=bh.finish();assert(B5sha==expectB5);cerr<<"B5 hash reproduced "<<B5sha<<"\n";
 vector<I>AB5(RB+21830340ULL);HashJ ah;bool first=true;for(size_t i=OFF-1560534;i<b.n;i++){Row r=b.rows[i];J a=ABval(b,B5,r);if(r.r>=5)AB5[i-OFF]=checked(a);ah.update(a,first);first=false;}
 string AB5sha=ah.finish();assert(AB5sha==expectAB5);cerr<<"AB5 hash reproduced "<<AB5sha<<"\n";
 // Sparse exact Aδ7 reach, complete rankwise census and inherited squared-norm controls.
 unordered_set<Key80,H80> reach;reach.reserve(2621440);
 for(auto [kk,val]:d7){int m=kk>>48;K t=to4(kk&((1ull<<48)-1));reach.insert(key4(m,t));for(int j:sym[m].hop)reach.insert(key4(j,t));for(int h=0;h<16;h++){K step=1ull<<(4*h);if((t>>(4*h))&15)reach.insert(key4(m,t-step));reach.insert(key4(m,t+step));}}
 unordered_map<K,I> ad67;ad67.reserve(1000000);vector<pair<Key80,I>> ad8;ad8.reserve(400000);array<cpp_int,3> ad2{};array<uint64_t,3> adrows{};
 for(auto r:reach){int k=rank4(r.t);assert(k>=6&&k<=8);I a=deltaA(r,k,d7);adrows[k-6]++;uint64_t w=weight4(r);ad2[k-6]+=cpp_int(w)*a*a;if(k==8){if(a)ad8.push_back({r,a});}else if(a)assert(ad67.emplace(key(r.m,to3(r.t)),a).second);}
 for(int j=0;j<3;j++)assert(adrows[j]==expectRows[j]&&ad2[j]==expectAD2[j]);unordered_set<Key80,H80>().swap(reach);
 cerr<<"Aδ7 sparse norms/census reproduced, rank8 active "<<ad8.size()<<"\n";
 // Release row coordinates before direct rank7 table. Base lookup and AB5 rank6 remain.
 b.releaseRows();Direct7 B;HashJ bh7;uint64_t count7=0,expanded7=0,nz=0;I maxB=0;
 cpp_int rawZero=0,rawNonzero=0,roundErr=0,roundWeight=0,g1gen=0,g2gen=0,h1gen=0,N2=2*N;
 enrank3(7,[&](Row r){
  K kk=((K)r.m<<48)|r.t;I dj=lookupSparse(d7,kk);J a=aval(b,base,r)+lookupSparse(ad67,kk);I bj;
  uint64_t ff=tf(r.t);assert(fac[8]%ff==0);uint64_t w=uint64_t(r.w)*(fac[8]/ff);cpp_int ww(w),aa=bigSigned(a);
  if(dj==0){bj=checked(a);rawZero+=ww*aa*aa;}
  else{cpp_int t=N*aa-M*dj,u=t>=0?t:-t;cpp_int v=(2*u+N)/N2;if(t<0)v=-v;bj=checked(getJ(v));cpp_int er=N*v-t,ae=er>=0?er:-er;assert(2*ae<=N);rawNonzero+=ww*t*t;roundErr+=ww*er*er;g1gen+=ww*D*dj*bj;}
  assert(abs(bj)<=b7bound);if(bj)nz++;maxB=max(maxB,abs(bj));roundWeight+=ww;g2gen+=ww*bj*bj;h1gen+=ww*bj*D*aa;
  B.put(r.m,r.t,bj);bh7.update(bj,count7==0);count7++;expanded7+=r.w;
 });
 string B7sha=bh7.finish();cpp_int raw=D*D*(N*N*rawZero+rawNonzero);assert(count7==K7&&expanded7==2194901280ULL&&raw==target7&&4*roundErr<=N*N*roundWeight&&B7sha==expectB7);
 cerr<<"B7 hash reproduced "<<count7<<" nonzero "<<nz<<" SHA "<<B7sha<<" raw rank7 matched\n";
 // New B6 direction: Q2=Q−947B7, Q6=Dqprime; AQ6=D(Aqprime+Aδ7)+k5 AB5+k7 AB7.
 // Need signed128 B6 and exact rank6 old AB7 controls.
 const size_t N6=21830340;
 vector<J>B6(N6);vector<I>AB76(N6);HashJ bh6;cpp_int raw6=0,err6=0,weight6=0,g1new=0,g2new=0,h1new=0;
 array<cpp_int,7> ctrl6{};uint64_t cnt6=0,ex6=0,nz6=0;J max6=0,maxAB7=0;
 cpp_int ceilE2=(-M2p+N2p-1)/N2p;assert(ceilE2<=91);
 // Normative worst-case from fixed parent guard (signed64 AB5 and B7 actual bound) and D normalization.
 J normbound=J(maxbase)*295+J(48)*maxd+J(1177)*INT64_MAX/D+J(947)*b7bound*204/D+10;
 assert(normbound<(J(1)<<65)&&normbound*204<(J(1)<<73));
 cerr<<"B6 signed128 prelock bound "<<bigSigned(normbound)<<" AB6 "<<bigSigned(normbound*204)<<"\n";
 cpp_int denom=N2p*D,den2=2*denom;
 enrank3(6,[&](Row r){
  K kk=((K)r.m<<48)|r.t;U ix=b.get(r.m,r.t);assert(ix>=END);J aold=J(D)*(aval(b,base,r)+lookupSparse(ad67,kk))+J(k5)*AB5[ix-OFF];
  J ab7=AB7_3(B,r);AB76[ix-END]=checked(ab7);maxAB7=max(maxAB7,ab7<0?-ab7:ab7);
  J Q=J(D)*base[ix],AQ=aold+J(k7)*ab7;cpp_int qx=bigSigned(Q),ax=bigSigned(AQ),u7=bigSigned(ab7),ao=bigSigned(aold);
  cpp_int t=N2p*ax-M2p*qx,u=t>=0?t:-t,v=(2*u+denom)/den2;if(t<0)v=-v;J bj=getJ(v);
  assert((bj<0?-bj:bj)<=normbound);B6[ix-END]=bj;max6=max(max6,bj<0?-bj:bj);if(bj)nz6++;
  cpp_int er=denom*v-t,ae=er>=0?er:-er;assert(2*ae<=denom);
  uint64_t ff=tf(r.t);assert(fac[8]%ff==0);cpp_int w(uint64_t(r.w)*(fac[8]/ff));
  raw6+=w*t*t;err6+=w*er*er;weight6+=w;g1new+=w*qx*v;g2new+=w*v*v;h1new+=w*v*ax;
  ctrl6[4]+=w*ao*u7;ctrl6[5]+=w*u7*u7;ctrl6[6]+=w*qx*u7;
  bh6.update(bj,cnt6==0);cnt6++;ex6+=r.w;
 });
 string B6sha=bh6.finish();assert(cnt6==N6&&ex6==698377680ULL&&raw6==target6&&4*err6<=denom*denom*weight6);
 assert(ctrl6==expect7mom[0]);cerr<<"B6 frozen "<<cnt6<<" nonzero "<<nz6<<" SHA "<<B6sha<<" raw rank6/AB7 controls matched\n";
 auto get6=[&](int m,K t){U i=b.get(m,t);assert(i>=END);return B6[i-END];};
 auto AB6val=[&](Row r){
  int k=r.r,m=r.m;K t=r.t;J v=0;
  if(k==5)for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*get6(m,t+(1ull<<(3*h)));}
  if(k==6){v=-J(12)*get6(m,t);for(int j:sym[m].hop)v-=J(4)*get6(j,t);}
  if(k==7)for(int h=0;h<16;h++){int n=(t>>(3*h))&7,s=(m&(1<<h))?3:-3;if(n)v-=J(s)*n*get6(m,t-(1ull<<(3*h)));}
  return v;
 };
 array<array<cpp_int,7>,8> sums{};array<uint64_t,8> counts{},expanded{};array<cpp_int,7> ctrl7{};J maxAB6=0;HashJ abh6;bool first6=true;
 for(int k=5;k<=7;k++){
  enrank3(k,[&](Row r){
   K kk=((K)r.m<<48)|r.t;U ix=k<=6?b.get(r.m,r.t):0;I dj=k==7?lookupSparse(d7,kk):0;
   J Qold=k<=6?J(D)*base[ix]:J(D)*dj;J AQold=J(D)*(aval(b,base,r)+(k>=6?lookupSparse(ad67,kk):0));
   if(k==5){Qold+=J(k5)*B5[ix-OFF];AQold+=J(k5)*AB5[ix-OFF];}
   if(k==6)AQold+=J(k5)*AB5[ix-OFF];
   I bb7=k==7?B.get(r.m,r.t):0;J ab7=k==6?AB76[ix-END]:k==7?AB7_3(B,r):0;
   J Q=Qold+J(k7)*bb7,AQ=AQold+J(k7)*ab7;
   J bv=k==6?B6[ix-END]:0,ab=AB6val(r);maxAB6=max(maxAB6,ab<0?-ab:ab);assert((ab<0?-ab:ab)<=normbound*204);
   uint64_t ff=tf(r.t);assert(fac[8]%ff==0);cpp_int w(uint64_t(r.w)*(fac[8]/ff)),qj=bigSigned(Q),aj=bigSigned(AQ),uj=bigSigned(ab),bj=bigSigned(bv);
   if(bv){sums[k][0]+=w*qj*bj;sums[k][1]+=w*bj*bj;sums[k][2]+=w*bj*aj;sums[k][3]+=w*bj*uj;}
   sums[k][4]+=w*aj*uj;sums[k][5]+=w*uj*uj;sums[k][6]+=w*qj*uj;
   if(k==7){cpp_int qo=bigSigned(Qold),ao=bigSigned(AQold),b7(bb7),u7=bigSigned(ab7);
    ctrl7[0]+=w*qo*b7;ctrl7[1]+=w*b7*b7;ctrl7[2]+=w*b7*ao;ctrl7[3]+=w*b7*u7;ctrl7[4]+=w*ao*u7;ctrl7[5]+=w*u7*u7;ctrl7[6]+=w*qo*u7;}
   counts[k]++;expanded[k]+=r.w;abh6.update(ab,first6);first6=false;
  });cerr<<"rank "<<k<<" exact AB6 complete "<<counts[k]<<"\n";
 }
 string AB6sha=abh6.finish();assert(ctrl7==expect7mom[1]&&sums[6][0]==g1new&&sums[6][1]==g2new&&sums[6][2]==h1new);
 array<cpp_int,7> total{};ofstream o("moments.json");o<<"{\"B5sha\":\""<<B5sha<<"\",\"AB5sha\":\""<<AB5sha<<"\",\"B7sha\":\""<<B7sha<<"\",\"B6sha\":\""<<B6sha<<"\",\"AB6sha\":\""<<AB6sha<<"\",\"rawRank6\":\""<<raw6<<"\",\"totalParentResidual\":\""<<N2p*N2p*S2p-N2p*M2p*M2p<<"\",\"roundingError\":\""<<err6<<"\",\"roundingWeight\":\""<<weight6<<"\",\"B6nonzero\":"<<nz6<<",\"maxB6\":\""<<bigSigned(max6)<<"\",\"maxAB6\":\""<<bigSigned(maxAB6)<<"\",\"ranks\":[";
 for(int k=5;k<=7;k++){if(k>5)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<counts[k]<<",\"expanded\":"<<expanded[k]<<",\"moments\":[";for(int j=0;j<7;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";total[j]+=sums[k][j];}o<<"]}";}
 o<<"],\"moments\":[";for(int j=0;j<7;j++){if(j)o<<",";o<<"\""<<total[j]<<"\"";}o<<"]}\n";assert(total[2]==total[6]);
 cerr<<"full AB6 complete, all parent AB7 controls matched\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=8;j++)fac[j]=fac[j-1]*j;if(string(argv[1])=="preflight")preflight6();else if(string(argv[1])=="exact")exact6();else return 2;}
