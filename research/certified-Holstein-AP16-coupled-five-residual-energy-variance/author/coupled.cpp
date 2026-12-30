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
#include <memory>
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
using J=__int128_t;using W=__uint128_t;
cpp_int big(W x){uint64_t v[2]={(uint64_t)x,(uint64_t)(x>>64)};cpp_int a;mpz_import(a.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,v);return a;}
cpp_int bigSigned(J x){return x>=0?big(W(x)):-big(W(-x));}
I checked(J x){assert(x>=-J(INT64_MAX)&&x<=J(INT64_MAX));return (I)x;}
struct HashJ{
 SHA256_CTX ctx;string buf;HashJ(){SHA256_Init(&ctx);buf.reserve(1<<20);buf="[";}
 void update(J x,bool first){if(!first)buf.push_back(',');buf.push_back('"');buf+=bigSigned(x).get_str();buf.push_back('"');if(buf.size()>=(1<<20)){SHA256_Update(&ctx,buf.data(),buf.size());buf.clear();}}
 string finish(){buf.push_back(']');SHA256_Update(&ctx,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&ctx);static const char* digits="0123456789abcdef";string s;for(auto x:h){s.push_back(digits[x>>4]);s.push_back(digits[x&15]);}return s;}
};
template<class F>void tuples3(int rank,F func){
 auto rec=[&](auto self,int pos,int n,K t)->void{if(pos==15){func(t|((K)n<<45));return;}for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)));};rec(rec,0,rank,0);
}
template<class F>void enrank3(int rank,F func){tuples3(rank,[&](K t){for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)rank,(uint8_t)w});}});}
constexpr I D=65536;
constexpr int64_t K5=-1177;
constexpr uint64_t LIMIT=1536ull*1024*1024;
uint64_t choose(int a,int b){uint64_t x=1;for(int j=1;j<=b;j++)x=x*(a-j+1)/j;return x;}
struct Ordinal{
 CompactMap map;array<size_t,9> off{};array<int,65536> rid;
 Ordinal():map(1ull<<19){rid.fill(-1);assert(reps.size()==440);for(size_t j=0;j<reps.size();j++)rid[reps[j]]=j;
  U k=0;for(int r=0;r<=7;r++){off[r]=k;tuples3(r,[&](K t){map.put(t,k++);});assert(k-off[r]==choose(15+r,15));}off[8]=k;assert(k==choose(23,16));}
};
template<class V>struct Table{
 const Ordinal& o;size_t start,span;vector<V> val;vector<uint8_t> bit;
 Table(const Ordinal& x,int l,int h):o(x),start(o.off[l]),span(o.off[h+1]-start),val(span*440),bit((span*440+7)/8){}
 size_t slot(int m,K t,bool known=false)const{int rep=sym[m].rep;assert(o.rid[rep]>=0);U q=o.map.get(known?t:canon(m,t));assert(q>=start&&q<start+span);return size_t(o.rid[rep])*span+(q-start);}
 void put(int m,K t,V x){size_t i=slot(m,t,true);assert(!(bit[i>>3]&(1u<<(i&7))));val[i]=x;bit[i>>3]|=1u<<(i&7);}
 V get(int m,K t)const{size_t i=slot(m,t);assert(bit[i>>3]&(1u<<(i&7)));return val[i];}
};
struct Reader {
 FILE*f;array<unsigned char,1<<16>b{};size_t i=0,n=0;bool first=true,done=false;
 Reader(const char* p){f=fopen(p,"rb");assert(f);assert(next()=='[');}
 ~Reader(){fclose(f);}
 int next(){if(i==n){n=fread(b.data(),1,b.size(),f);i=0;if(!n)return EOF;}return b[i++];}
 I value(){assert(!done);int ch=next();if(!first){assert(ch==',');ch=next();}first=false;assert(ch=='"');ch=next();bool neg=false;if(ch=='-'){neg=true;ch=next();}assert(ch>='0'&&ch<='9');uint64_t v=0;while(ch>='0'&&ch<='9'){assert(v<=(uint64_t(INT64_MAX)-(ch-'0'))/10);v=v*10+(ch-'0');ch=next();}assert(ch=='"');return neg?-I(v):I(v);}
 void end(){assert(next()==']');int c;while((c=next())!=EOF)assert(c=='\n'||c=='\r'||c==' '||c=='\t');done=true;}
};
J mag(J a){return a<0?-a:a;}
J toJ(const cpp_int& x){cpp_int a=x<0?-x:x;assert(mpz_sizeinbase(a.get_mpz_t(),2)<=120);uint64_t v[2]={0,0};size_t k=0;mpz_export(v,&k,-1,sizeof(uint64_t),0,0,a.get_mpz_t());assert(k<=2);W w=(W(v[1])<<64)|v[0];return x<0?-J(w):J(w);}
uint64_t metric(Row r){uint64_t f=tf(r.t);assert(fac[8]%f==0);return uint64_t(r.w)*(fac[8]/f);}
J aval(const Table<I>& b,Row r){int k=r.r;J v=0;if(k<=6){v=J(4*k-36)*b.get(r.m,r.t);for(int j:sym[r.m].hop)v-=J(4)*b.get(j,r.t);}for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)v-=J(s)*n*b.get(r.m,r.t-d);if(k<6)v-=J(s)*b.get(r.m,r.t+d);}return v;}
template<class V>J action(const Table<V>& b,Row r,int rank){int k=r.r;if(abs(k-rank)>1)return 0;J v=0;if(k==rank){v=J(4*k-36)*b.get(r.m,r.t);for(int j:sym[r.m].hop)v-=J(4)*b.get(j,r.t);}
 for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(k==rank+1&&n)v-=J(s)*n*b.get(r.m,r.t-d);if(k==rank-1)v-=J(s)*b.get(r.m,r.t+d);}return v;}
cpp_int rounded(const cpp_int& t,const cpp_int& den){assert(den>0);cpp_int a=t<0?-t:t,q=(2*a+den)/(2*den);if(t<0)q=-q;cpp_int err=q*den-t;assert(2*abs(err)<=den);return q;}
struct Sparse {
 vector<K> keys;vector<I> values;size_t mask;
 Sparse(size_t cap):keys(cap,UINT64_MAX),values(cap),mask(cap-1){assert((cap&(cap-1))==0);}
 void put(K k,I v){size_t i=CompactMap::hash(k)&mask;while(keys[i]!=UINT64_MAX){assert(keys[i]!=k);i=(i+1)&mask;}keys[i]=k;values[i]=v;}
 I get(K k)const{size_t i=CompactMap::hash(k)&mask;while(keys[i]!=k){if(keys[i]==UINT64_MAX)return 0;i=(i+1)&mask;}return values[i];}
};
int rankof(K t){int r=0;for(int h=0;h<16;h++)r+=(t>>(3*h))&7;return r;}
Row rowkey(K k){int m=k>>48;K t=k&((1ull<<48)-1);assert(sym[m].rep==m&&canon(m,t)==t);K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}return Row{t,(uint16_t)m,(uint8_t)rankof(t),(uint8_t)(len*sym[m].sz)};}
J adelta(const Sparse& d,Row r){int m=r.m,k=r.r;K t=r.t;J v=0;
 if(k==7){v=-J(8)*d.get(key(m,t));for(int j:sym[m].hop)v-=J(4)*d.get(key(j,t));}
 else {assert(k==6);for(int h=0;h<16;h++){int s=(m&(1<<h))?3:-3;v-=J(s)*d.get(key(m,t+(1ull<<(3*h))));}}
 return v;
}
struct Controls{
 cpp_int N[4],M[4],S[4]; // q'', Q1, Q2, Q*
 struct BC{cpp_int raw,err,weight,g1,g2,h1;I max;string sha;};array<BC,8>b;
 array<BC,5>c;
 array<uint64_t,2> adr{};array<cpp_int,2> adn{};
 array<cpp_int,7> ctrl6{};cpp_int oldG[3][3],oldT[3][3];
 Controls(){ifstream f("controls.txt");for(int j=0;j<4;j++)f>>N[j]>>M[j]>>S[j];
 for(int r:{5,7,6}){auto &p=b[r];f>>p.raw>>p.err>>p.weight>>p.g1>>p.g2>>p.h1>>p.max>>p.sha;}
 for(int r:{3,4}){auto&p=c[r];f>>p.raw>>p.err>>p.weight>>p.max>>p.sha;}
 for(int j=0;j<2;j++)f>>adr[j]>>adn[j];
 for(auto&v:ctrl6)f>>v;
 for(auto&row:oldG)for(auto&v:row)f>>v;for(auto&row:oldT)for(auto&v:row)f>>v;
 assert(f);for(int j=0;j<4;j++)assert(N[j]>0&&M[j]<0&&S[j]>0&&(-M[j]+N[j]-1)/N[j]<=91);
 }
};
struct Receipt{cpp_int raw,err,weight,g1,g2,h1;I max=0;uint64_t count=0;string sha;
 void check(const Controls::BC&p,bool checkg=true){assert(raw==p.raw&&err==p.err&&weight==p.weight&&max==p.max&&sha==p.sha);if(checkg)assert(g1==p.g1&&g2==p.g2&&h1==p.h1);}
};
void receiptJSON(ostream&o,const Receipt&r){o<<"{\"raw\":\""<<r.raw<<"\",\"error\":\""<<r.err<<"\",\"weight\":\""<<r.weight<<"\",\"g1\":\""<<r.g1<<"\",\"g2\":\""<<r.g2<<"\",\"h1\":\""<<r.h1<<"\",\"max\":"<<r.max<<",\"count\":"<<r.count<<",\"sha\":\""<<r.sha<<"\"}";}
int main(){
omp_set_dynamic(0);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=8;j++)fac[j]=fac[j-1]*j;
 auto start=chrono::steady_clock::now();array<uint64_t,8> rows{},expanded{};for(int r=0;r<=7;r++)enrank3(r,[&](Row a){rows[r]++;expanded[r]+=a.w;});
 uint64_t s5=0,s6=0;for(int r=0;r<=7;r++){assert(expanded[r]==12870*choose(15+r,15));if(r<=6)s6+=rows[r];if(r<=5)s5+=rows[r];}
 assert(s5==8188064&&s6==30018404&&rows[5]==6237090&&rows[6]==21830340&&rows[7]==68596440);
 uint64_t slots=440*(choose(22,16)+choose(20,15)+choose(21,15)+choose(22,15)+choose(18,15)+choose(19,15));
 uint64_t mem=8*slots+(slots+7)/8+12*(1ull<<19)+16*((1ull<<21)+(1ull<<18))+24ull*1024*1024+256ull*1024*1024;
 ofstream pre("preflight.json");pre<<"{\"rows\":[";for(int r=0;r<=7;r++){if(r)pre<<",";pre<<rows[r];}pre<<"],\"expanded\":[";for(int r=0;r<=7;r++){if(r)pre<<",";pre<<expanded[r];}pre<<"],\"slots\":"<<slots<<",\"conservativeBytes\":"<<mem<<",\"censusSeconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"}\n";pre.close();assert(mem<=LIMIT);
 cerr<<"PREFLIGHT total bank slots "<<slots<<" conservative bytes "<<mem<<"\n";
 Ordinal ord;Controls ctrl;auto base=make_unique<Table<I>>(ord,0,6);auto b5=make_unique<Table<I>>(ord,5,5);auto c3=make_unique<Table<I>>(ord,3,3);auto c4=make_unique<Table<I>>(ord,4,4);
 // Lockstep original q5 and Aq5 source, no retained q5 array.
 Reader qr("/tmp/ap16_center_m5/q5.json"),ar("/tmp/ap16_m5_residual/bank6.json");I maxbase=0;uint64_t qcount=0,acount=0;HashJ qhash;
 for(int r=0;r<=6;r++)enrank3(r,[&](Row x){I q=r<=5?qr.value():0,a=ar.value();if(r<=5)qcount++;acount++;assert(abs(q)<=1000000000000LL&&abs(a)<=190000000000000LL);I v=checked(-J(32204)*q-J(1086)*a);maxbase=max(maxbase,abs(v));base->put(x.m,x.t,v);qhash.update(v,acount==1);});qr.end();ar.end();assert(qcount==s5&&acount==s6);
 string qsha=qhash.finish();assert(qsha=="92f317eeeaaad3a98efccf0e3a017c9401b91cf1e35ac525c25b22d10deb845e");cerr<<"qprime canonical PASS max "<<maxbase<<"\n";
 assert(J(maxbase)*295+1<(J(1)<<65));assert(J(maxbase)*204<(J(1)<<72));
 Receipt rec5;HashJ h5;auto&N0=ctrl.N[0];auto&M0=ctrl.M[0];
 enrank3(5,[&](Row x){J a=aval(*base,x);assert(mag(a)<=J(maxbase)*204);I q=base->get(x.m,x.t);cpp_int aa=bigSigned(a),t=N0*aa-M0*q,b=rounded(t,N0);I v=checked(toJ(b));assert(mag(J(v))<=J(maxbase)*295+1);b5->put(x.m,x.t,v);h5.update(v,rec5.count++==0);rec5.max=max(rec5.max,abs(v));cpp_int w=metric(x),er=N0*b-t;rec5.raw+=w*t*t;rec5.err+=w*er*er;rec5.weight+=w;rec5.g1+=w*q*b;rec5.g2+=w*b*b;rec5.h1+=w*b*aa;});
 rec5.sha=h5.finish();rec5.check(ctrl.b[5]);assert(rec5.count==rows[5]&&4*rec5.err<=N0*N0*rec5.weight);cerr<<"B5 canonical/old moments PASS\n";
 cpp_int cG[3][3]{},cT[3][3]{};cG[0][0]=ctrl.N[3];cT[0][0]=ctrl.M[3];array<Receipt,5> crec;
 auto&Ns=ctrl.N[3];auto&Ms=ctrl.M[3];J cbound=J(maxbase)*295+J(1177)*48*rec5.max/D+2;assert(cbound<(J(1)<<66)&&cbound*204<(J(1)<<74));
 for(int r:{3,4}){Table<I>&c=r==3?*c3:*c4;auto&rec=crec[r];HashJ hh;enrank3(r,[&](Row x){J aa=aval(*base,x),a=J(D)*aa;if(r==4)a-=J(1177)*action(*b5,x,5);J q=J(D)*base->get(x.m,x.t);cpp_int u=bigSigned(a),v=bigSigned(q),raw=Ns*u-Ms*v,den=Ns*D,z=rounded(raw,den);I zz=checked(toJ(z));assert(mag(J(zz))<=cbound);c.put(x.m,x.t,zz);hh.update(zz,rec.count++==0);rec.max=max(rec.max,abs(zz));cpp_int w=metric(x),er=den*z-raw;rec.raw+=w*raw*raw;rec.err+=w*er*er;rec.weight+=w;int j=r-2;cG[0][j]+=w*v*z;cG[j][j]+=w*z*z;cT[0][j]+=w*u*z;});rec.sha=hh.finish();rec.check(ctrl.c[r],false);assert(rec.count==rows[r]&&4*rec.err<=Ns*Ns*D*D*rec.weight);int j=r-2;assert(cG[0][j]==ctrl.oldG[0][j]&&cG[j][j]==ctrl.oldG[j][j]&&cT[0][j]==ctrl.oldT[0][j]);cerr<<"C"<<r<<" canonical/old raw/round/G/T controls PASS\n";}
 // Sparse delta7 actual reach only ranks6/7. No new rank8 work.
 auto delta=make_unique<Sparse>(1ull<<18);auto ad=make_unique<Sparse>(1ull<<21);I maxdelta=0;
 {
 Reader dr("/tmp/ap16_m6_selected/delta.json");ifstream sel("/tmp/ap16_m6_selected/selection.tsv");string line;getline(sel,line);assert(line=="key\tAqprime\tweight7\tscore");vector<K> reach;reach.reserve(65536*24);uint64_t cnt=0;
 while(getline(sel,line)){size_t p=line.find('\t');assert(p!=string::npos);K k=stoull(line.substr(0,p));Row r=rowkey(k);assert(r.r==7);I v=dr.value();delta->put(k,v);maxdelta=max(maxdelta,abs(v));cnt++;reach.push_back(k);for(int j:sym[r.m].hop)reach.push_back(key(j,r.t));for(int h=0;h<16;h++)if((r.t>>(3*h))&7)reach.push_back(key(r.m,r.t-(1ull<<(3*h))));}
 dr.end();assert(cnt==65536&&reach.size()<=65536*24);sort(reach.begin(),reach.end());reach.erase(unique(reach.begin(),reach.end()),reach.end());array<uint64_t,2>ct{};array<cpp_int,2>sq{};
 for(K k:reach){Row r=rowkey(k);assert(r.r==6||r.r==7);I a=checked(adelta(*delta,r));ct[r.r-6]++;sq[r.r-6]+=cpp_int(metric(r))*a*a;if(a)ad->put(k,a);}
 assert(ct==ctrl.adr&&sq==ctrl.adn);cerr<<"A delta7 sparse rank6/7 exact reach/norm PASS "<<ct[0]<<" "<<ct[1]<<"\n";
 }
 auto b7=make_unique<Table<I>>(ord,7,7);Receipt rec7;HashJ h7;auto&N1=ctrl.N[1];auto&M1=ctrl.M[1];
 J B7bound=J(maxbase)*21+J(maxdelta)*(72+91)+1;assert(B7bound<(J(1)<<61)&&B7bound*204<(J(1)<<69));cpp_int rawZ=0,rawNZ=0;
 enrank3(7,[&](Row r){K k=((K)r.m<<48)|r.t;I dj=delta->get(k);J a=aval(*base,r)+ad->get(k);cpp_int w=metric(r),aa=bigSigned(a);I bv;
 if(dj==0){bv=checked(a);rawZ+=w*aa*aa;}
 else{cpp_int t=N1*aa-M1*dj,z=rounded(t,N1);bv=checked(toJ(z));cpp_int er=N1*z-t;rawNZ+=w*t*t;rec7.err+=w*er*er;rec7.g1+=w*D*dj*bv;}
 assert(mag(J(bv))<=B7bound);rec7.max=max(rec7.max,abs(bv));rec7.weight+=w;rec7.g2+=w*bv*bv;rec7.h1+=w*bv*D*aa;b7->put(r.m,r.t,bv);h7.update(bv,rec7.count++==0);
 });
 rec7.raw=D*D*(N1*N1*rawZ+rawNZ);rec7.sha=h7.finish();rec7.check(ctrl.b[7]);assert(rec7.count==rows[7]&&4*rec7.err<=N1*N1*rec7.weight);cerr<<"B7 canonical/raw/round/old moments PASS "<<rec7.max<<"\n";
 delta.reset();
 auto b6=make_unique<Table<I>>(ord,6,6);Receipt rec6;HashJ h6;auto&N2=ctrl.N[2];auto&M2=ctrl.M[2];cpp_int den=N2*D;J b6bound=J(maxbase)*295+J(48)*maxdelta+J(1177)*INT64_MAX/D+J(947)*B7bound*204/D+10;assert(b6bound<(J(1)<<65)&&b6bound*204<(J(1)<<73));array<cpp_int,7>ctrl6{};cpp_int t56=0,t67=0;
 enrank3(6,[&](Row r){K k=((K)r.m<<48)|r.t;J ab5=action(*b5,r,5),ab7=action(*b7,r,7);J aold=J(D)*(aval(*base,r)+ad->get(k))-J(1177)*ab5,AQ=aold-J(947)*ab7,Q=J(D)*base->get(r.m,r.t);cpp_int q=bigSigned(Q),a=bigSigned(AQ),u7=bigSigned(ab7),ao=bigSigned(aold),raw=N2*a-M2*q,z=rounded(raw,den);I bv=checked(toJ(z));assert(mag(J(bv))<=b6bound);b6->put(r.m,r.t,bv);h6.update(bv,rec6.count++==0);rec6.max=max(rec6.max,abs(bv));cpp_int w=metric(r),er=den*z-raw;rec6.raw+=w*raw*raw;rec6.err+=w*er*er;rec6.weight+=w;rec6.g1+=w*q*z;rec6.g2+=w*z*z;rec6.h1+=w*z*a;ctrl6[4]+=w*ao*u7;ctrl6[5]+=w*u7*u7;ctrl6[6]+=w*q*u7;t56+=w*z*bigSigned(ab5);t67+=w*z*u7;});
 rec6.sha=h6.finish();rec6.check(ctrl.b[6]);assert(rec6.count==rows[6]&&4*rec6.err<=den*den*rec6.weight&&ctrl6==ctrl.ctrl6);cerr<<"B6 canonical/raw/round/old moments and AB7 rank6 controls PASS\n";
 ad.reset();
 // Full missing H and H² crosses. Indices 0..4 correspond ranks3..7.
 array<array<array<cpp_int,5>,5>,8> ss{};array<array<cpp_int,2>,8>s0c{};array<uint64_t,8> contractions{};
 cpp_int t45=0,t45rev=0,t56rev=0,t67rev=0,ct33=0,ct44=0,ct34=0,ct34rev=0;
 for(int r=2;r<=6;r++)enrank3(r,[&](Row x){
   J av[5]={action(*c3,x,3),action(*c4,x,4),action(*b5,x,5),action(*b6,x,6),action(*b7,x,7)};
   cpp_int a[5];for(int i=0;i<5;i++){assert(mag(av[i])<(J(1)<<75));a[i]=bigSigned(av[i]);}
   cpp_int w=metric(x);for(int i=0;i<2;i++)if(av[i])ss[r][i][i]+=w*a[i]*a[i];
   for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(j-i<=2&&av[i]&&av[j])ss[r][i][j]+=w*a[i]*a[j];
   if(r<=5){J aq=J(D)*aval(*base,x)-J(1177)*av[2]-J(1197)*av[3];cpp_int aqb=bigSigned(aq);for(int i=0;i<2;i++)if(av[i])s0c[r][i]+=w*aqb*a[i];}
   if(r==3){cpp_int c=c3->get(x.m,x.t);ct33+=w*c*a[0];ct34+=w*c*a[1];}
   if(r==4){cpp_int c=c4->get(x.m,x.t);ct44+=w*c*a[1];ct34rev+=w*c*a[0];t45+=w*c*a[2];}
   if(r==5){cpp_int c=b5->get(x.m,x.t);t45rev+=w*c*a[1];t56rev+=w*c*a[3];}
   contractions[r]++;
 });
 assert(ct33==ctrl.oldT[1][1]&&ct44==ctrl.oldT[2][2]&&ct34==ctrl.oldT[1][2]&&ct34==ct34rev&&t45==t45rev&&t56==t56rev);
 for(int r=2;r<=6;r++)assert(contractions[r]==rows[r]);cerr<<"Complete low-rank physical H/H² cross contractions PASS\n";
 base.reset();b5.reset();c3.reset();c4.reset();cerr<<"Released low-rank tables before rank7 stream\n";
 enrank3(7,[&](Row x){J a6=action(*b6,x,6),a7=action(*b7,x,7);assert(mag(a6)<(J(1)<<75)&&mag(a7)<(J(1)<<75));cpp_int w=metric(x),v=bigSigned(a6),u=bigSigned(a7);ss[7][3][4]+=w*v*u;t67rev+=w*b7->get(x.m,x.t)*v;contractions[7]++;});
 assert(t67==t67rev&&contractions[7]==rows[7]);cerr<<"Full rank7 H² overlap and T67 reverse PASS; no new rank8 evaluation\n";
 ofstream o("cross-moments.json");o<<"{\"qprimeSHA\":\""<<qsha<<"\",\"B5\":";receiptJSON(o,rec5);o<<",\"B6\":";receiptJSON(o,rec6);o<<",\"B7\":";receiptJSON(o,rec7);o<<",\"C3\":";receiptJSON(o,crec[3]);o<<",\"C4\":";receiptJSON(o,crec[4]);o<<",\"T45\":\""<<t45<<"\",\"T56\":\""<<t56<<"\",\"T67\":\""<<t67<<"\",\"reverse\":[\""<<t45rev<<"\",\""<<t56rev<<"\",\""<<t67rev<<"\"],\"ranks\":[";
 for(int r=2;r<=7;r++){if(r>2)o<<",";o<<"{\"rank\":"<<r<<",\"rows\":"<<contractions[r]<<",\"expanded\":"<<expanded[r]<<",\"S0C\":[\""<<s0c[r][0]<<"\",\""<<s0c[r][1]<<"\"],\"S\":[";for(int i=0;i<5;i++){if(i)o<<",";o<<"[";for(int j=0;j<5;j++){if(j)o<<",";o<<"\""<<ss[r][i][j]<<"\"";}o<<"]";}o<<"]}";}
 o<<"]}\n";cerr<<"All fixed cross-moment receipts frozen\n";
}
