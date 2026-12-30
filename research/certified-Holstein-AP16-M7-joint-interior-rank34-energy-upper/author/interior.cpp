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
 CompactMap map;array<size_t,8> off{};array<int,65536> rid;
 Ordinal():map(1ull<<18){rid.fill(-1);assert(reps.size()==440);for(size_t j=0;j<reps.size();j++)rid[reps[j]]=j;
  U k=0;for(int r=0;r<=6;r++){off[r]=k;tuples3(r,[&](K t){map.put(t,k++);});assert(k-off[r]==choose(15+r,15));}off[7]=k;assert(k==choose(22,16));}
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
J aval(const Table<I>& b,Row r){int k=r.r;J v=J(4*k-36)*b.get(r.m,r.t);for(int j:sym[r.m].hop)v-=J(4)*b.get(j,r.t);for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)v-=J(s)*n*b.get(r.m,r.t-d);if(k<6)v-=J(s)*b.get(r.m,r.t+d);}return v;}
template<class V>J action(const Table<V>& b,Row r,int rank){int k=r.r;if(abs(k-rank)>1)return 0;J v=0;if(k==rank){v=J(4*k-36)*b.get(r.m,r.t);for(int j:sym[r.m].hop)v-=J(4)*b.get(j,r.t);}
 for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(k==rank+1&&n)v-=J(s)*n*b.get(r.m,r.t-d);if(k==rank-1)v-=J(s)*b.get(r.m,r.t+d);}return v;}
cpp_int rounded(const cpp_int& t,const cpp_int& den){assert(den>0);cpp_int a=t<0?-t:t,q=(2*a+den)/(2*den);if(t<0)q=-q;cpp_int err=q*den-t;assert(2*abs(err)<=den);return q;}
int main(){omp_set_dynamic(0);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=8;j++)fac[j]=fac[j-1]*j;
 array<uint64_t,7> rows{},expanded{};
 for(int r=0;r<=6;r++)enrank3(r,[&](Row a){rows[r]++;expanded[r]+=a.w;});
 uint64_t s5=0,s6=0;for(int r=0;r<=6;r++){assert(expanded[r]==12870*choose(15+r,15));s6+=rows[r];if(r<=5)s5+=rows[r];}
 assert(s5==8188064&&s6==30018404&&rows[5]==6237090&&rows[6]==21830340);
 uint64_t baseSlots=440*choose(22,16),b5Slots=440*choose(20,15),cSlots=440*(choose(18,15)+choose(19,15));
 uint64_t mem=8*(baseSlots+b5Slots)+16*cSlots+(baseSlots+b5Slots+cSlots+7)/8+12*(1ull<<18)+384ull*1024*1024;
 ofstream pre("preflight.json");pre<<"{\"rows\":[";for(int r=0;r<=6;r++){if(r)pre<<",";pre<<rows[r];}pre<<"],\"expanded\":[";for(int r=0;r<=6;r++){if(r)pre<<",";pre<<expanded[r];}pre<<"],\"baseSlots\":"<<baseSlots<<",\"B5Slots\":"<<b5Slots<<",\"CSlots\":"<<cSlots<<",\"conservativeBytes\":"<<mem<<"}\n";pre.close();assert(mem<=LIMIT);
 cerr<<"PREFLIGHT rows "<<s6<<" slots "<<baseSlots<<" memory "<<mem<<"\n";
 Ordinal ord;Table<I> base(ord,0,6),b5(ord,5,5);Table<J> c3(ord,3,3),c4(ord,4,4);
 Reader qr("/tmp/ap16_center_m5/q5.json"),ar("/tmp/ap16_m5_residual/bank6.json");I maxbase=0;uint64_t qcount=0,acount=0;HashJ qhash;
 for(int r=0;r<=6;r++)enrank3(r,[&](Row x){I q=r<=5?qr.value():0,a=ar.value();if(r<=5)qcount++;acount++;assert(abs(q)<=1000000000000LL&&abs(a)<=190000000000000LL);I v=checked(-J(32204)*q-J(1086)*a);maxbase=max(maxbase,abs(v));base.put(x.m,x.t,v);qhash.update(v,acount==1);});qr.end();ar.end();assert(qcount==s5&&acount==s6);
 string qsha=qhash.finish();cerr<<"qprime complete "<<acount<<" max "<<maxbase<<" SHA "<<qsha<<"\n";
 cpp_int N0,M0,N,M,oldRaw,oldErr;ifstream parent("parent-exact.txt");parent>>N0>>M0>>N>>M>>oldRaw>>oldErr;assert(parent&&N0>0&&N>0&&M0<0&&M<0&&(-M+N-1)/N==91&&(-M0+N0-1)/N0==91);
 J bbound=J(maxbase)*295+1;assert(bbound<(J(1)<<65));HashJ bh;cpp_int raw=0,err=0,wtotal=0;I maxb=0;uint64_t bc=0;
 enrank3(5,[&](Row x){J a=aval(base,x);assert(mag(a)<=J(maxbase)*204);I q=base.get(x.m,x.t);cpp_int t=N0*bigSigned(a)-M0*q,b=rounded(t,N0);J bj=toJ(b);assert(mag(bj)<=bbound);I bv=checked(bj);maxb=max(maxb,abs(bv));b5.put(x.m,x.t,bv);bh.update(bv,bc++==0);cpp_int w=metric(x);raw+=w*t*t;cpp_int e=N0*b-t;err+=w*e*e;wtotal+=w;});
 string bsha=bh.finish();assert(bc==rows[5]&&bsha=="ccd112413f37578c7b9cbe5d9e04a1f86a88ffc56798d9edac5b93853cb0d7ce"&&raw==oldRaw&&err==oldErr&&4*err<=N0*N0*wtotal&&maxb==11821110353620192LL);cerr<<"B5 fixed bank/hash and exact controls reproduced max "<<maxb<<"\n";
 cpp_int G[3][3]{},T[3][3]{};G[0][0]=N;T[0][0]=M;J cbound=J(maxbase)*295+J(1177)*48*maxb/D+2;assert(cbound<(J(1)<<66)&&cbound*204<(J(1)<<74));cerr<<"signed128 C bound "<<bigSigned(cbound)<<" action "<<bigSigned(cbound*204)<<"\n";
 array<cpp_int,5> cr{},ce{},cw{};array<string,5> ch{};array<J,5> cm{};array<uint64_t,5> cc{};
 auto Q=[&](Row x){J v=J(D)*base.get(x.m,x.t);if(x.r==5)v+=J(K5)*b5.get(x.m,x.t);return v;};
 for(int r=3;r<=4;r++){Table<J>& c=r==3?c3:c4;HashJ hh;enrank3(r,[&](Row x){J aq0=aval(base,x);assert(mag(aq0)<=J(maxbase)*204);J a=J(D)*aq0;if(r==4){J v=action(b5,x,5);assert(mag(v)<=J(maxb)*48);a+=J(K5)*v;}J q=Q(x);cpp_int aa=bigSigned(a),qq=bigSigned(q),rraw=N*aa-M*qq,den=N*D,cv=rounded(rraw,den);J z=toJ(cv);assert(mag(z)<=cbound);c.put(x.m,x.t,z);hh.update(z,cc[r]++==0);cm[r]=max(cm[r],mag(z));cpp_int w=metric(x),er=den*cv-rraw;cr[r]+=w*rraw*rraw;ce[r]+=w*er*er;cw[r]+=w;int j=r-2;G[0][j]+=w*qq*cv;G[j][j]+=w*cv*cv;T[0][j]+=w*aa*cv;});ch[r]=hh.finish();assert(cc[r]==rows[r]&&4*ce[r]<=N*N*D*D*cw[r]);cerr<<"C"<<r<<" fixed rows "<<cc[r]<<" max "<<bigSigned(cm[r])<<" SHA "<<ch[r]<<"\n";}
 G[1][0]=G[0][1];G[2][0]=G[0][2];T[1][0]=T[0][1];T[2][0]=T[0][2];
 cpp_int alt3=0,alt4=0,t34r=0;array<uint64_t,7> contraction{};
 for(int r=2;r<=5;r++)enrank3(r,[&](Row x){J a3=action(c3,x,3),a4=action(c4,x,4),q=Q(x);assert(mag(a3)<=cbound*204&&mag(a4)<=cbound*204);cpp_int w=metric(x),aa3=bigSigned(a3),aa4=bigSigned(a4),qq=bigSigned(q);alt3+=w*qq*aa3;alt4+=w*qq*aa4;if(r==3){cpp_int c=bigSigned(c3.get(x.m,x.t));T[1][1]+=w*c*aa3;T[1][2]+=w*c*aa4;}if(r==4){cpp_int c=bigSigned(c4.get(x.m,x.t));T[2][2]+=w*c*aa4;t34r+=w*c*aa3;}contraction[r]++;});
 T[2][1]=t34r;assert(alt3==T[0][1]&&alt4==T[0][2]&&T[1][2]==T[2][1]);for(int r=2;r<=5;r++)assert(contraction[r]==rows[r]);
 ofstream o("pencil.json");o<<"{\"qprimeSHA\":\""<<qsha<<"\",\"B5SHA\":\""<<bsha<<"\",\"B5Raw\":\""<<raw<<"\",\"B5RoundingError\":\""<<err<<"\",\"maxbase\":"<<maxbase<<",\"maxB5\":"<<maxb<<",\"Cbound\":\""<<bigSigned(cbound)<<"\",\"directions\":[";
 for(int r=3;r<=4;r++){if(r>3)o<<",";o<<"{\"rank\":"<<r<<",\"rows\":"<<cc[r]<<",\"expanded\":"<<expanded[r]<<",\"sha\":\""<<ch[r]<<"\",\"max\":\""<<bigSigned(cm[r])<<"\",\"rawResidual\":\""<<cr[r]<<"\",\"roundingError\":\""<<ce[r]<<"\",\"weight\":\""<<cw[r]<<"\"}";}
 o<<"],\"G\":[";for(int i=0;i<3;i++){if(i)o<<",";o<<"[";for(int j=0;j<3;j++){if(j)o<<",";o<<"\""<<G[i][j]<<"\"";}o<<"]";}o<<"],\"T\":[";for(int i=0;i<3;i++){if(i)o<<",";o<<"[";for(int j=0;j<3;j++){if(j)o<<",";o<<"\""<<T[i][j]<<"\"";}o<<"]";}o<<"],\"alternate\":[\""<<alt3<<"\",\""<<alt4<<"\",\""<<t34r<<"\"],\"contractionRows\":[";for(int r=2;r<=5;r++){if(r>2)o<<",";o<<contraction[r];}o<<"]}\n";
 cerr<<"Exact G/T physical pencil and independent cross-contraction identities complete\n";
}
