#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
#include <unordered_set>
#include <gmpxx.h>
#include <openssl/sha.h>
#include <omp.h>
using namespace std;using K=uint64_t;using U=uint32_t;using I=int64_t;using Z=mpz_class;using F=mpq_class;
constexpr uint64_t PCAP=1500000,QCAP=4000000;constexpr K PMASK=(1ULL<<49)-1;constexpr I SCALE=1000000000000LL;
size_t pow2(size_t n){size_t p=1;while(p<n)p<<=1;return p;}
struct Map{
 vector<K> keys;vector<U> vals;size_t mask;U n=0;
 Map(size_t cap):keys(cap,UINT64_MAX),vals(cap),mask(cap-1){assert(cap&&(cap&(cap-1))==0);}
 static K hash(K x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
 U find(K k)const{size_t i=hash(k)&mask;while(keys[i]!=k){if(keys[i]==UINT64_MAX)return UINT32_MAX;i=(i+1)&mask;}return vals[i];}
 pair<U,bool> insert(K k){size_t i=hash(k)&mask;while(keys[i]!=UINT64_MAX){if(keys[i]==k)return {vals[i],false};i=(i+1)&mask;}keys[i]=k;vals[i]=n;return {n++,true};}
};
struct Param{I phi=0,shi=0,B=0;Z den,base;array<Z,6> ae;array<array<Z,71>,7> cost,au,ad;};
array<Param,128> par;
I L,Wi[7],Ti[6],Fi[7][72],costP[7][2][71];
struct Edge{U j;I f;};
template<class Fun>void neighbors(K k,Fun fn){
 int e=k>>49;K t=k&PMASK;
 for(int j=0;j<6;j++)if((e>>j&3)==1||(e>>j&3)==2)fn((K(e^(3<<j))<<49)|t,0,0,j,0);
 for(int j=0;j<7;j++)if(e>>j&1){int r=(t>>(7*j))&127;K step=1ull<<(7*j);assert(r<=94);
 if(r)fn(k-step,0,1,j,r);
 fn(k+step,0,2,j,r);
 }
}
I ceilScaled(const F&v){assert(v>=0);Z num=v.get_num()*SCALE,den=v.get_den(),q;mpz_cdiv_q(q.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());assert(q.fits_slong_p()&&q>=0);return q.get_si();}
struct Sha{
 SHA256_CTX c;string buf;Sha(){SHA256_Init(&c);buf.reserve(1<<20);}
 void add(const string&s){buf+=s;if(buf.size()>1<<20){SHA256_Update(&c,buf.data(),buf.size());buf.clear();}}
 string finish(){SHA256_Update(&c,buf.data(),buf.size());unsigned char x[32];SHA256_Final(x,&c);const char*h="0123456789abcdef";string s;for(auto v:x){s+=h[v>>4];s+=h[v&15];}return s;}
};
constexpr uint64_t SC=1000000000ULL;
constexpr uint64_t OLD_S=4538035,S_CAP=5065073,T_CAP=12085916;
constexpr int wnum[7]={12,29,38,42,38,29,12},tnum[6]={10,33,57,57,33,10};
vector<K> S,T;
struct Coeff{Z den,shift;array<Z,7> w;array<Z,6> hop;array<array<Z,95>,7> up,down;};
array<Coeff,128> cf;
F sqrtup(int r){Z x=Z(r)*Z("100000000000000000000"),y;mpz_sqrt(y.get_mpz_t(),x.get_mpz_t());return F(y+1,Z("10000000000"));}
F ratio_upper(int j,int r,bool up){F a=F(3*wnum[j],400);if(up)return a*(r+1<=2?F(3,2):sqrtup(r+1));return a*(r==0?F(0):r<=2?F(2*r,3):sqrtup(r));}
Z scaled(F a,const Z&d){a.canonicalize();assert(d%a.get_den()==0);return a.get_num()*(d/a.get_den());}
int occ(K k,int j){return (k>>(7*j))&127;}
void coeffs(const vector<int>&es){for(int e:es){auto&c=cf[e];auto&p=par[e];Z d=Z("12000000000000")*p.phi;mpz_lcm(d.get_mpz_t(),d.get_mpz_t(),p.den.get_mpz_t());c.den=d;
 F ds=F(167,500);for(int j=0;j<7;j++)if(e>>j&1)ds+=F(9*wnum[j],800);c.shift=scaled(ds,d);assert(c.shift*L==p.shi*d);
 for(int j=0;j<7;j++){c.w[j]=scaled(F(wnum[j],200),d);for(int r=0;r<=94;r++){c.up[j][r]=scaled(ratio_upper(j,r,true),d);c.down[j][r]=scaled(ratio_upper(j,r,false),d);
 if(r<=70){Z row=c.w[j]*r;if(e>>j&1)row+=scaled(F(9*wnum[j],800),d)-c.up[j][r]-c.down[j][r];assert(row*p.den==p.cost[j][r]*d);}}}
 Z base=c.shift;for(int j=0;j<6;j++)if((e>>j&3)==1||(e>>j&3)==2){int ep=e^(3<<j);c.hop[j]=scaled(F(Z(tnum[j])*par[ep].phi,Z(200)*p.phi),d);base-=c.hop[j];assert(c.hop[j]*p.den==p.ae[j]*d);}
 // p.base includes -lambda minus electron hops, not oscillator shift.
 Z b=scaled(F(167,500),d);for(int j=0;j<6;j++)b-=c.hop[j];assert(b*p.den==p.base*d);
 }}
Z diagint(K k){auto&c=cf[k>>49];Z x=c.shift;for(int j=0;j<7;j++)x+=c.w[j]*occ(k,j);return x;}
const Z& edgeint(K k,int kind,int j,int r){auto&c=cf[k>>49];return kind==0?c.hop[j]:kind==1?c.down[j][r]:c.up[j][r];}
double numeric_edge(int kind,int j,int r){return kind==0?tnum[j]/200.:3*wnum[j]/400.*sqrt(double(kind==1?r:r+1));}
double chi(K k,I maxphi){double z=double(par[k>>49].phi)/maxphi;for(int j=0;j<7;j++){int r=occ(k,j);if(r>=1)z*=1.5;if(r>=2)z*=1.5/sqrt(2.);}return z;}
struct Matrix{vector<U> off,nb;vector<double> val,diag;size_t n;Matrix(const Map&map,uint64_t links):n(S.size()){off.reserve(n+1);nb.reserve(links);val.reserve(links);diag.reserve(n);
for(K k:S){off.push_back(nb.size());auto dg=diagint(k);diag.push_back(dg.get_d()/cf[k>>49].den.get_d());assert(diag.back()>0);neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);if(ix!=UINT32_MAX){nb.push_back(ix);val.push_back(numeric_edge(kind,j,r));}});}off.push_back(nb.size());assert(nb.size()==links);}
void apply(const vector<double>&x,vector<double>&y)const{
#pragma omp parallel for schedule(static)
for(size_t i=0;i<n;i++){double v=diag[i]*x[i];for(U j=off[i];j<off[i+1];j++)v-=val[j]*x[nb[j]];y[i]=v;}}};
double dot(const vector<double>&a,const vector<double>&b){double p[2]={};
#pragma omp parallel num_threads(2)
{int t=omp_get_thread_num();for(size_t i=a.size()*t/2;i<a.size()*(t+1)/2;i++)p[t]+=a[i]*b[i];}return p[0]+p[1];}
bool cg(const Matrix&A,vector<double>&x,const vector<double>&b){size_t n=A.n;vector<double>r=b,z(n),p(n),Ap(n);x.assign(n,0.);for(size_t i=0;i<n;i++)p[i]=z[i]=r[i]/A.diag[i];double rz=dot(r,z),target=sqrt(dot(b,b))*1e-11;assert(target>0);double rr=0;
for(int j=0;j<5000;j++){A.apply(p,Ap);double den=dot(p,Ap);if(!(den>0&&isfinite(den)&&rz>0&&isfinite(rz))){cerr<<"CG nonpositive direction step "<<j<<" denominator "<<setprecision(17)<<den<<"\n";return false;}double a=rz/den;
#pragma omp parallel for schedule(static)
for(size_t i=0;i<n;i++){x[i]+=a*p[i];r[i]-=a*Ap[i];}
rr=sqrt(dot(r,r));if(j%50==0)cerr<<"CG "<<j+1<<" residual "<<rr<<" target "<<target<<"\n";if(rr<=target){A.apply(x,Ap);for(size_t i=0;i<n;i++)Ap[i]-=b[i];cerr<<"CG converged "<<j+1<<" recurrence "<<rr<<" true "<<sqrt(dot(Ap,Ap))<<" target "<<target<<"\n";return true;}
#pragma omp parallel for schedule(static)
for(size_t i=0;i<n;i++)z[i]=r[i]/A.diag[i];
double nr=dot(r,z),beta=nr/rz;rz=nr;
#pragma omp parallel for schedule(static)
for(size_t i=0;i<n;i++)p[i]=z[i]+beta*p[i];
}cerr<<"CG nonconverged residual "<<rr<<"\n";return false;}
int main(){omp_set_dynamic(0);omp_set_num_threads(2);ifstream f("n3-input.txt");f>>L;for(I&x:Wi)f>>x;for(I&x:Ti)f>>x;for(auto&row:Fi)for(I&x:row)f>>x;for(auto&j:costP)for(auto&o:j)for(I&x:o)f>>x;
int n,ne;uint64_t P,Q,EPP,EPQ;f>>n>>P>>Q>>EPP>>EPQ>>ne;assert(n==3&&P==1244326&&Q==3293709&&EPP==7362746&&EPQ==3947309&&ne==35);vector<int>es;I maxphi=0;
for(int i=0;i<ne;i++){int e;f>>e;auto&z=par[e];f>>z.B>>z.phi>>z.shi>>z.den>>z.base;for(auto&x:z.ae)f>>x;for(auto*ar:{&z.cost,&z.au,&z.ad})for(auto&row:*ar)for(auto&v:row)f>>v;es.push_back(e);assert(__builtin_popcount((unsigned)e)==3&&z.phi>0&&z.den>0);maxphi=max(maxphi,z.phi);}assert(f);coeffs(es);
S.reserve(S_CAP);
{
Map pmap(pow2(2*P));Map qmap(pow2(2*Q));
for(int e:es){I suff[8]={};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);
auto rec=[&](auto self,int j,I budget,K t)->void{if(j==7){K k=(K(e)<<49)|t;assert(pmap.insert(k).second);S.push_back(k);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=budget)self(self,j+1,budget-v,t|(K(r)<<(7*j)));}};rec(rec,0,par[e].B,0);}
assert(S.size()==P);uint64_t a=0,b=0;for(size_t i=0;i<P;i++)neighbors(S[i],[&](K y,I,int,int,int){if(pmap.find(y)!=UINT32_MAX)a++;else{b++;if(qmap.insert(y).second){assert(S.size()<OLD_S);S.push_back(y);}}});
assert(a==EPP&&b==EPQ&&S.size()==OLD_S&&qmap.n==Q);
}

{
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();

assert(S.size()==OLD_S&&links==29695570&&ext==11116585&&T.size()==6096733&&graph=="655df57c49ebe80f5f70beb6e2f3094084da5d0e7b3afbe3733ab25cb823f39a");
vector<I>oldm(S.size());ifstream om("old-witness.tsv");for(size_t i=0;i<S.size();i++){K k;assert(om>>k>>oldm[i]);assert(k==S[i]&&oldm[i]>0);}K unused;assert(!(om>>unused));
vector<K>bad,add;ifstream fi("fail-T.tsv");string header;getline(fi,header);assert(header=="key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12");K k;Z n10,d10,n12,u12,d12;
while(fi>>k>>n10>>d10>>n12>>u12>>d12){assert((bad.empty()||bad.back()<k)&&binary_search(T.begin(),T.end(),k)&&map.find(k)==UINT32_MAX&&n10<=0&&u12<0);Z row=diagint(k)*SC;neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);I q=ix==UINT32_MAX?SC:oldm[ix];row-=edgeint(k,kind,j,r)*q;});assert(row*d10==n10*cf[k>>49].den&&row<=0);bad.push_back(k);add.push_back(k);neighbors(k,[&](K y,I,int,int,int){if(map.find(y)==UINT32_MAX)add.push_back(y);});}
assert(bad.size()==6563);sort(add.begin(),add.end());add.erase(unique(add.begin(),add.end()),add.end());assert(add.size()<=13*bad.size());ofstream ad("added.tsv");for(K x:add)ad<<x<<"\n";ofstream bd("old-fail-keys.tsv");for(K x:bad)bd<<x<<"\n";ad.close();bd.close();
for(K x:add)S.push_back(x);assert(S.size()<=S_CAP);cerr<<"Fixed prior graph/failing keys reproduced; added "<<add.size()<<" rows\n";
vector<K>().swap(T);
}

{
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();

assert(S.size()==4558108&&links==29836340&&ext==11125332&&T.size()==6086191&&graph=="4a8a0adee35719d2ca3ab1067e72f84932dcc00c80311b4305e29da434ec882f");
vector<I>oldm(S.size());ifstream om("parent-witness.tsv");for(size_t i=0;i<S.size();i++){K k;assert(om>>k>>oldm[i]);assert(k==S[i]&&oldm[i]>0);}K unused;assert(!(om>>unused));
vector<K>bad,add;ifstream fi("fail-T2.tsv");string header;getline(fi,header);assert(header=="key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12");K k;Z n10,d10,n12,u12,d12;
while(fi>>k>>n10>>d10>>n12>>u12>>d12){assert((bad.empty()||bad.back()<k)&&binary_search(T.begin(),T.end(),k)&&map.find(k)==UINT32_MAX&&n10<=0&&u12<0);Z row=diagint(k)*SC;neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);I q=ix==UINT32_MAX?SC:oldm[ix];row-=edgeint(k,kind,j,r)*q;});assert(row*d10==n10*cf[k>>49].den&&row<=0);bad.push_back(k);add.push_back(k);neighbors(k,[&](K y,I,int,int,int){if(map.find(y)==UINT32_MAX)add.push_back(y);});}
assert(bad.size()==388);sort(add.begin(),add.end());add.erase(unique(add.begin(),add.end()),add.end());assert(add.size()<=13*bad.size());ofstream ad("added2.tsv");for(K x:add)ad<<x<<"\n";ofstream bd("old-fail-keys2.tsv");for(K x:bad)bd<<x<<"\n";ad.close();bd.close();
for(K x:add)S.push_back(x);assert(S.size()<=S_CAP);cerr<<"Fixed targeted parent graph/failing keys reproduced; added "<<add.size()<<" rows\n";
vector<K>().swap(T);
}

{
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();

assert(S.size()==4559844&&links==29847132&&ext==11127886&&T.size()==6086069&&graph=="ad10b79fbd6fc33b28727978d9c6c9c7682ed8e5348c3728a19a713d6678c09a");
vector<I>oldm(S.size());ifstream om("second-witness.tsv");for(size_t i=0;i<S.size();i++){K k;assert(om>>k>>oldm[i]);assert(k==S[i]&&oldm[i]>0);}K unused;assert(!(om>>unused));
vector<K>bad,add;ifstream fi("fail-T3.tsv");string header;getline(fi,header);assert(header=="key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12");K k;Z n10,d10,n12,u12,d12;
auto maybe=[&](K y){if(map.find(y)==UINT32_MAX)add.push_back(y);};
while(fi>>k>>n10>>d10>>n12>>u12>>d12){assert((bad.empty()||bad.back()<k)&&binary_search(T.begin(),T.end(),k)&&map.find(k)==UINT32_MAX&&n10<=0&&u12<0);Z row=diagint(k)*SC;neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);I q=ix==UINT32_MAX?SC:oldm[ix];row-=edgeint(k,kind,j,r)*q;});assert(row*d10==n10*cf[k>>49].den&&row<=0);bad.push_back(k);maybe(k);neighbors(k,[&](K y,I,int,int,int){maybe(y);neighbors(y,[&](K z,I,int,int,int){maybe(z);});});}
assert(bad.size()==56);sort(add.begin(),add.end());add.erase(unique(add.begin(),add.end()),add.end());assert(add.size()<=145*bad.size());ofstream ad("added3.tsv");for(K x:add)ad<<x<<"\n";ofstream bd("old-fail-keys3.tsv");for(K x:bad)bd<<x<<"\n";ad.close();bd.close();
for(K x:add)S.push_back(x);assert(S.size()<=S_CAP);cerr<<"Fixed second parent graph/failing keys reproduced; added "<<add.size()<<" rows by two-hop union\n";
vector<K>().swap(T);
}

{
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();

assert(S.size()==4560980&&links==29854232&&ext==11129808&&T.size()==6086033&&graph=="777e64b257f03c290d6c9a461be8639fd9fbc792ab1b4f0a606e6c8488b0ba1d");
vector<I>oldm(S.size());ifstream om("third-witness.tsv");for(size_t i=0;i<S.size();i++){K k;assert(om>>k>>oldm[i]);assert(k==S[i]&&oldm[i]>0);}K unused;assert(!(om>>unused));
vector<K>bad,add;ifstream fi("fail-T4.tsv");string header;getline(fi,header);assert(header=="key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12");K k;Z n10,d10,n12,u12,d12;
while(fi>>k>>n10>>d10>>n12>>u12>>d12){assert((bad.empty()||bad.back()<k)&&binary_search(T.begin(),T.end(),k)&&map.find(k)==UINT32_MAX&&n10<=0&&u12<0);Z row=diagint(k)*SC;neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);I q=ix==UINT32_MAX?SC:oldm[ix];row-=edgeint(k,kind,j,r)*q;});assert(row*d10==n10*cf[k>>49].den&&row<=0);bad.push_back(k);}
assert(bad.size()==18);ifstream fk("fail-keys4.tsv");for(K x:bad){K y;assert(fk>>y&&y==x);}assert(!(fk>>k));
unordered_set<K>visited;visited.reserve(316242);vector<K>layer=bad;for(K x:bad)assert(visited.insert(x).second);for(int depth=1;depth<=4;depth++){vector<K>next;for(K x:layer)neighbors(x,[&](K y,I,int,int,int){if(visited.insert(y).second){assert(visited.size()<=316242);next.push_back(y);}});sort(next.begin(),next.end());cerr<<"Radius layer "<<depth<<" new graph keys "<<next.size()<<"\n";layer.swap(next);}for(K x:visited)if(map.find(x)==UINT32_MAX)add.push_back(x);sort(add.begin(),add.end());assert(add.size()<=316242);ofstream ad("added4.tsv");for(K x:add)ad<<x<<"\n";ofstream bd("old-fail-keys4.tsv");for(K x:bad)bd<<x<<"\n";ad.close();bd.close();
for(K x:add)S.push_back(x);assert(S.size()<=S_CAP);cerr<<"Fixed third parent graph/failing keys reproduced; added "<<add.size()<<" rows by four-hop union\n";
vector<K>().swap(T);
}

{
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();

assert(S.size()==4565073&&links==29879578&&ext==11137920&&T.size()==6085916&&graph=="501ec53f3bf02c0f0e00db4a4ad8a25e37866888ad5742d1c678c7a0ca72cea2");
vector<I>oldm(S.size());ifstream om("fourth-witness.tsv");for(size_t i=0;i<S.size();i++){K k;assert(om>>k>>oldm[i]);assert(k==S[i]&&oldm[i]>0);}K unused;assert(!(om>>unused));
vector<K>bad,add;ifstream fi("fail-T5.tsv");string header;getline(fi,header);assert(header=="key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12");K k;Z n10,d10,n12,u12,d12;
while(fi>>k>>n10>>d10>>n12>>u12>>d12){assert((bad.empty()||bad.back()<k)&&binary_search(T.begin(),T.end(),k)&&map.find(k)==UINT32_MAX&&n10<=0&&u12<0);Z row=diagint(k)*SC;neighbors(k,[&](K y,I,int kind,int j,int r){U ix=map.find(y);I q=ix==UINT32_MAX?SC:oldm[ix];row-=edgeint(k,kind,j,r)*q;});assert(row*d10==n10*cf[k>>49].den&&row<=0);bad.push_back(k);}
assert(bad.size()==8);ifstream fk("fail-keys5.tsv");for(K x:bad){K y;assert(fk>>y&&y==x);}assert(!(fk>>k));
unordered_set<K>visited;visited.reserve(2000000);vector<K>layer=bad;for(K x:bad)assert(visited.insert(x).second);
bool capped=false;size_t newrows=bad.size();for(int depth=1;depth<=8;depth++){vector<K>next;for(K x:layer){if(capped)break;neighbors(x,[&](K y,I,int,int,int){if(capped)return;if(visited.insert(y).second){if(map.find(y)==UINT32_MAX)newrows++;if(visited.size()>2000000||newrows>500000){capped=true;return;}next.push_back(y);}});}if(capped){cerr<<"Radius8 capacity stop layer "<<depth<<" visited "<<visited.size()<<" newrows "<<newrows<<"\n";ofstream o("certificate.json");o<<"{\"status\":\"capacity-nonwin\",\"visited\":"<<visited.size()<<",\"newrows\":"<<newrows<<",\"layer\":"<<depth<<"}\n";return 0;}sort(next.begin(),next.end());cerr<<"Radius layer "<<depth<<" new graph keys "<<next.size()<<" total visited "<<visited.size()<<" added count "<<newrows<<"\n";layer.swap(next);}
for(K x:visited)if(map.find(x)==UINT32_MAX)add.push_back(x);sort(add.begin(),add.end());assert(add.size()==newrows&&add.size()<=500000);ofstream ad("added5.tsv");for(K x:add)ad<<x<<"\n";ofstream bd("old-fail-keys5.tsv");for(K x:bad)bd<<x<<"\n";ad.close();bd.close();
for(K x:add)S.push_back(x);assert(S.size()<=S_CAP);cerr<<"Fixed fourth parent graph/failing keys reproduced; added "<<add.size()<<" rows by eight-hop union\n";
vector<K>().swap(T);
}
sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());Map map(pow2(2*S.size()));for(K k:S)assert(map.insert(k).second);
uint64_t links=0,ext=0;T.reserve(12*S.size());Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");neighbors(k,[&](K y,I,int kind,int j,int r){if(map.find(y)!=UINT32_MAX){links++;gh.add("E "+to_string(k)+" "+to_string(y)+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(y);}});}
assert(links%2==0&&links<=12*S.size());sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");string graph=gh.finish();
uint64_t mem=S.capacity()*8+map.keys.capacity()*8+map.vals.capacity()*4+links*12+(S.size()+1)*4+S.size()*8*11+T.capacity()*8+256ull*1024*1024;
cerr<<"PREFLIGHT P "<<P<<" Qc "<<Q<<" S "<<S.size()<<" directed "<<links<<" ext directed "<<ext<<" T "<<T.size()<<" bytes "<<mem<<" graph "<<graph<<"\n";
ofstream pre("preflight.json");pre<<"{\"P\":"<<P<<",\"Qc\":"<<Q<<",\"S\":"<<S.size()<<",\"EPP\":"<<EPP<<",\"EPQ\":"<<EPQ<<",\"internalDirected\":"<<links<<",\"externalDirected\":"<<ext<<",\"T\":"<<T.size()<<",\"conservativeBytes\":"<<mem<<",\"graphSHA\":\""<<graph<<"\"}\n";pre.close();
if(S.size()>S_CAP||T.size()>T_CAP||mem>uint64_t(3.5*1024*1024*1024)){ofstream o("certificate.json");o<<"{\"status\":\"capacity-nonwin\"}\n";return 0;}
vector<I> m(S.size());{
Matrix A(map,links);vector<double>b(S.size()),x,chis(S.size());
#pragma omp parallel for schedule(static)
for(size_t i=0;i<S.size();i++){K k=S[i];Z d=diagint(k);neighbors(k,[&](K,int64_t,int kind,int j,int r){d-=edgeint(k,kind,j,r);});auto&den=cf[k>>49].den;double def=max(0.,-d.get_d()/den.get_d());chis[i]=chi(k,maxphi);b[i]=chis[i]*(def+1e-6);}
if(!cg(A,x,b)){ofstream o("certificate.json");o<<"{\"status\":\"CG-nonwin\"}\n";return 0;}
Sha qh;ofstream out("witness.tsv");for(size_t i=0;i<S.size();i++){double y=double(SC)*(1+x[i]/chis[i]);assert(isfinite(y)&&y>=0.5&&y<double(INT64_MAX));m[i]=llround(y);assert(m[i]>0);string row=to_string(S[i])+" "+to_string(m[i])+"\n";out<<row;qh.add(row);}out.close();cerr<<"FROZEN witness "<<qh.finish()<<"\n";
}
// exact direct rows, no Schur. Compare rational margins across per-mask denominators.
struct Stat{uint64_t count=0,bad=0;Z minnum,minden;K mink=0;bool init=false;};
auto test=[&](const vector<K>&keys,bool inside){Stat stats[2];
#pragma omp parallel num_threads(2)
{int th=omp_get_thread_num();auto&st=stats[th];for(size_t i=keys.size()*th/2;i<keys.size()*(th+1)/2;i++){K k=keys[i];auto&den=cf[k>>49].den;I v=inside?m[i]:SC;Z row=diagint(k)*v;neighbors(k,[&](K y,I,int kind,int j,int r){U idx=map.find(y);I z=idx==UINT32_MAX?SC:m[idx];row-=edgeint(k,kind,j,r)*z;});st.count++;if(row<=0)st.bad++;if(!st.init||row*st.minden<st.minnum*den){st.init=true;st.minnum=row;st.minden=den;st.mink=k;}}}
Stat a=stats[0],b=stats[1];a.count+=b.count;a.bad+=b.bad;if(b.init&&(!a.init||b.minnum*a.minden<a.minnum*b.minden)){a.minnum=b.minnum;a.minden=b.minden;a.mink=b.mink;a.init=true;}return a;};
Stat a=test(S,true);cerr<<"S exact rows "<<a.count<<" bad "<<a.bad<<" min "<<a.minnum<<"/"<<a.minden<<"\n";Stat b=test(T,false);cerr<<"T exact rows "<<b.count<<" bad "<<b.bad<<" min "<<b.minnum<<"/"<<b.minden<<"\n";
ofstream o("certificate.json");o<<"{\"status\":\""<<(a.bad||b.bad?"row-nonwin":"pass")<<"\",\"S_count\":"<<a.count<<",\"S_bad\":"<<a.bad<<",\"S_min_num\":\""<<a.minnum<<"\",\"S_min_den\":\""<<a.minden<<"\",\"S_min_key\":"<<a.mink<<",\"T_count\":"<<b.count<<",\"T_bad\":"<<b.bad<<",\"T_min_num\":\""<<b.minnum<<"\",\"T_min_den\":\""<<b.minden<<"\",\"T_min_key\":"<<b.mink<<"}\n";
}
