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
#include <chrono>
#include <ctime>
#include <climits>
#include <openssl/sha.h>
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
uint64_t fac[6];
cpp_int facG[6];
uint64_t tf(K t){uint64_t a=1;for(int h=0;h<16;h++)a*=fac[(t>>(3*h))&7];return a;}
template<class F> void en(int M,F func){
 auto rec=[&](auto self,int pos,int n,K t,int r)->void{
  if(pos==15){t|=(K)n<<45;for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)r,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)),r);
 };
 for(int r=0;r<=M;r++)rec(rec,0,r,0,r);
}
using J=__int128_t;using W=__uint128_t;using F=mpq_class;
constexpr int M=5,STEPS=160;constexpr uint64_t CAP=1536ull*1024*1024,LCAP=250000000;
cpp_int big(W x){uint64_t a[2]={(uint64_t)x,(uint64_t)(x>>64)};cpp_int z;mpz_import(z.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,a);return z;}
cpp_int bsign(J x){return x<0?-big(W(-x)):big(W(x));}
double clocksec(){timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
F powq(F x,int n){F r=1;for(int i=0;i<n;i++)r*=x;return r;}
F pol[2][6][6];I pl[2][6][6],L;double pd[2][6][6];I maxPL;
void coeffs(){
 cpp_int common=1;
 for(int si=0;si<2;si++){F d=F(si?3:-3,4);for(int r=0;r<=5;r++)for(int s=0;s<=5;s++){F p=0;for(int l=0;l<=min(r,s);l++)p+=powq(d,r-l)*powq(-d,s-l)/F(fac[l]*fac[r-l]*fac[s-l]);p*=fac[r];p.canonicalize();pol[si][r][s]=p;mpz_lcm(common.get_mpz_t(),common.get_mpz_t(),p.get_den().get_mpz_t());}}
 assert(common.fits_slong_p()&&common>0);L=common.get_si();maxPL=0;
 for(int si=0;si<2;si++)for(int r=0;r<=5;r++)for(int s=0;s<=5;s++){F p=pol[si][r][s];assert(p/F(fac[r])==pol[1-si][s][r]/F(fac[s]));assert(common%p.get_den()==0);cpp_int z=p.get_num()*(common/p.get_den());assert(z.fits_slong_p());pl[si][r][s]=z.get_si();assert(pl[si][r][s]!=INT64_MIN);maxPL=max(maxPL,abs(pl[si][r][s]));pd[si][r][s]=p.get_d();}
 assert(pol[0][0][0]==1&&pol[1][0][0]==1);
 cpp_int bound=cpp_int(4)*16*21*maxPL*maxPL*cpp_int("1000000000000000");assert(bound<(cpp_int(1)<<125));
 ofstream o("overlaps.json");o<<"{\"L\":"<<L<<",\"maxPL\":"<<maxPL<<",\"hopRowBound\":\""<<bound<<"\",\"P\":[";for(int si=0;si<2;si++){if(si)o<<",";o<<"[";for(int r=0;r<=5;r++){if(r)o<<",";o<<"[";for(int s=0;s<=5;s++){if(s)o<<",";o<<"\""<<pol[si][r][s].get_str()<<"\"";}o<<"]";}o<<"]";}o<<"]}\n";
 cerr<<"Exact Weyl P reverse/factorial checks PASS L "<<L<<" maxPL "<<maxPL<<" signed128 row bound "<<bound<<"\n";
}
uint64_t choose(int a,int b){uint64_t v=1;for(int i=1;i<=b;i++)v=v*(a-i+1)/i;return v;}
struct Basis{
 vector<Row>rows;unordered_map<K,U>ordinal;array<int,65536>ri;vector<U>direct;uint64_t expanded=0;size_t span;
 Basis(){ri.fill(-1);assert(reps.size()==440);for(size_t i=0;i<reps.size();i++)ri[reps[i]]=i;span=choose(21,16);assert(span==20349);ordinal.reserve(span*2);
 auto rec=[&](auto self,int pos,int n,K t)->void{if(pos==15){K q=t|(K(n)<<45);U i=ordinal.size();assert(ordinal.emplace(q,i).second);return;}for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|(K(j)<<(3*pos)));};for(int r=0;r<=M;r++)rec(rec,0,r,0);assert(ordinal.size()==span);
 direct.assign(span*440,UINT32_MAX);rows.reserve(8188064);en(M,[&](Row r){size_t slot=size_t(ri[r.m])*span+ordinal.at(r.t);assert(direct[slot]==UINT32_MAX);direct[slot]=rows.size();rows.push_back(r);expanded+=r.w;});assert(rows.size()==8188064&&expanded==261891630);
 }
 U get(int m,K t)const{int mr=sym[m].rep;assert(ri[mr]>=0);size_t slot=size_t(ri[mr])*span+ordinal.at(canon(m,t));U i=direct[slot];assert(i!=UINT32_MAX);return i;}
};
template<class FN> void edges(Row r,FN fn){
 int m=r.m;K t=r.t;
 for(int h=0;h<16;h++){int n=(t>>(3*h))&7,s=(m&(1<<h))?1:-1;K d=1ull<<(3*h);if(n&&r.r==5)fn(m,t-d,0,-3*s*n,0,0,0.);if(r.r==4)fn(m,t+d,0,-3*s,0,0,0.);}
 for(int mp:sym[m].hop){unsigned out=(m^mp)&m,inn=(m^mp)&mp;assert(pop(out)==1&&pop(inn)==1);int j=__builtin_ctz(out),k=__builtin_ctz(inn);assert((j+1)%16==k||(k+1)%16==j);
 int rj=(t>>(3*j))&7,rk=(t>>(3*k))&7,sp=r.r-rj-rk;assert(sp>=0&&sp<=5);K clear=t&~((7ull<<(3*j))|(7ull<<(3*k)));
 for(int sj=0;sj<=M-sp;sj++)for(int sk=0;sk<=M-sp-sj;sk++){if(r.r<5&&sj+sk+sp<5)continue;K u=clear|(K(sj)<<(3*j))|(K(sk)<<(3*k));I a=pl[0][rj][sj],b=pl[1][rk][sk];fn(mp,u,1,0,a,b,pd[0][rj][sj]*pd[1][rk][sk]);}
 }
}
constexpr size_t N4=1950974,N5=6237090;
struct Rec{uint64_t links=0,hop=0,ons=0,self=0,dup=0,zero=0,phop=0,pons=0;};
struct Census{Rec part[3];uint64_t mem=0;double secs=0;};
int kindpart(int r,int s){if(r<5){assert(s==5);return 0;}return s<5?1:2;}
Census preflight(const Basis& b){
 auto ts=clocksec();Census c;uint64_t physical=0;array<uint64_t,6>rnum{},exp{};
 for(int m=0;m<65536;m++)if(pop(m)==8)for(int mp:sym[m].hop){assert(find(sym[mp].hop.begin(),sym[mp].hop.end(),m)!=sym[mp].hop.end());physical++;}assert(physical==109824);
 for(size_t i=0;i<b.rows.size();i++){auto r=b.rows[i];rnum[r.r]++;exp[r.r]+=r.w;array<array<U,368>,3>tar{};array<size_t,3>cts{};edges(r,[&](int m,K t,int kind,I v,I a,I d,double){U j=b.get(m,t);int p=kindpart(r.r,b.rows[j].r);auto &x=c.part[p];assert(cts[p]<tar[p].size());tar[p][cts[p]++]=j;x.links++;if(j==i)x.self++;if(kind){x.hop++;x.phop+=r.w;if(!a||!d)x.zero++;}else{x.ons++;x.pons+=r.w;assert(v!=0);}});for(int p=0;p<3;p++){sort(tar[p].begin(),tar[p].begin()+cts[p]);for(size_t j=1;j<cts[p];j++)if(tar[p][j]==tar[p][j-1])c.part[p].dup++;}}
 assert(rnum[5]==N5);uint64_t tot=0;for(int p=0;p<3;p++){auto x=c.part[p];assert(x.phop==(p==2?2766905856ULL:1439792640ULL));assert(x.pons==(p==2?0:16*12870*choose(19,15)));assert(x.links==x.hop+x.ons);tot+=x.links;}
 for(int r=0;r<=5;r++)assert(exp[r]==12870*choose(15+r,15));uint64_t nn=b.rows.size();c.mem=nn*24+440*b.span*4+256ull*1024*1024+16ull*1024*1024;c.secs=clocksec()-ts;
 ofstream o("preflight.json");o<<"{\"rows\":"<<nn<<",\"links\":"<<tot<<",\"physicalHops\":"<<physical<<",\"memoryBytes\":"<<c.mem<<",\"seconds\":"<<setprecision(17)<<c.secs<<",\"part\":[";for(int p=0;p<3;p++){auto x=c.part[p];if(p)o<<",";o<<"{\"links\":"<<x.links<<",\"hop\":"<<x.hop<<",\"ons\":"<<x.ons<<",\"self\":"<<x.self<<",\"dup\":"<<x.dup<<",\"zero\":"<<x.zero<<",\"phop\":"<<x.phop<<",\"pons\":"<<x.pons<<"}";}o<<"],\"ranks\":[";for(int r=0;r<=5;r++){if(r)o<<",";o<<"{\"r\":"<<r<<",\"rows\":"<<rnum[r]<<",\"expanded\":"<<exp[r]<<"}";}o<<"]}\n";o.close();cerr<<"Census "<<nn<<" rep rows "<<tot<<" raw links "<<c.mem<<" memory "<<c.secs<<"s\n";if(tot>LCAP||c.mem>CAP)exit(3);return c;
}
struct Act{J v0=0,v1=0;uint64_t hop=0,ons=0,phop=0,pons=0;};
Act apply(const Basis&b,const vector<I>&q,size_t i,int p){auto r=b.rows[i];Act z;if(p==2)z.v0=J(2)*(4*r.r-63)*q[i];edges(r,[&](int m,K t,int kind,I v,I a,I d,double){U j=b.get(m,t);if(kindpart(r.r,b.rows[j].r)!=p)return;I u=q[j];if(kind){z.v1-=J(4)*a*d*u;z.hop++;z.phop+=r.w;}else{z.v0+=J(v)*u;z.ons++;z.pons+=r.w;}});J bound=J(4)*16*21*J(maxPL)*maxPL*1000000000000000LL;assert(z.v1>=-bound&&z.v1<=bound&&z.v0>-(J(1)<<62)&&z.v0<(J(1)<<62));return z;}
struct Moment{cpp_int norm=0,m0=0,m1=0;uint64_t hop=0,ons=0,phop=0,pons=0;void add(uint64_t w,I u,Act z){cpp_int wu=cpp_int(w)*u;norm+=wu*u;m0+=wu*bsign(z.v0);m1+=wu*bsign(z.v1);hop+=z.hop;ons+=z.ons;phop+=z.phop;pons+=z.pons;}void join(const Moment&o){norm+=o.norm;m0+=o.m0;m1+=o.m1;hop+=o.hop;ons+=o.ons;phop+=o.phop;pons+=o.pons;}};
uint64_t weight(Row r){auto a=tf(r.t);assert(120%a==0);return r.w*(120/a);}
void load4(const Basis&b,vector<I>&q){ifstream f("../ap16_partial_displacement_m4/q.tsv");for(size_t i=0;i<N4;i++){K k;assert(f>>k>>q[i]);auto r=b.rows[i];assert(k==(((K)r.m<<48)|r.t)&&r.r<5&&q[i]>=-1000000000000LL&&q[i]<=1000000000000LL);}K k;assert(!(f>>k));}
I rounded(Act z,const cpp_int&zn,const cpp_int&dd){cpp_int a=bsign(z.v0)*(dd/2)+zn*bsign(z.v1),d=dd*64;bool s=a<0;if(s)a=-a;cpp_int out=(2*a+d)/(2*d);assert(out<=cpp_int("1000000000000000"));return s?-out.get_si():out.get_si();}
void writeMoment(ofstream&o,const Moment &x){o<<"{\"N\":\""<<x.norm<<"\",\"M0\":\""<<x.m0<<"\",\"M1\":\""<<x.m1<<"\",\"hop\":"<<x.hop<<",\"ons\":"<<x.ons<<",\"phop\":"<<x.phop<<",\"pons\":"<<x.pons<<"}";}
void check(const Moment&x,const Rec&r){assert(x.hop==r.hop&&x.ons==r.ons&&x.phop==r.phop&&x.pons==r.pons);}
int run(){
 Basis b;Census c=preflight(b);vector<I>q(b.rows.size(),0);load4(b,q);
 cpp_int z;ifstream zz("zhat.txt");assert(zz>>z);assert(z>0&&z<(cpp_int(1)<<48));cpp_int dd=(cpp_int(1)<<48)*L*L,zn=z;
 // denominator L²*2^48, so znumerator is z; onsite v0/2.
 Moment cross[2];const size_t block=65536;
 auto first=clocksec();
 #pragma omp parallel num_threads(2)
 {int id=omp_get_thread_num();Moment m;
 #pragma omp for schedule(static)
 for(size_t i=N4;i<N4+block;i++){Act a=apply(b,q,i,1);q[i]=rounded(a,zn,dd);m.add(weight(b.rows[i]),q[i],a);}
 cross[id].join(m);}
 double dt=clocksec()-first;double forecast=2*dt*(double(N5)/block)*3+120;double remain=stod(getenv("DEADLINE_MONOTONIC"))-clocksec();ofstream fc("forecast.json");fc<<"{\"firstBlock\":"<<block<<",\"seconds\":"<<setprecision(17)<<dt<<",\"forecast\":"<<forecast<<",\"remain\":"<<remain<<",\"pass\":"<<(forecast<remain?"true":"false")<<"}\n";fc.close();cerr<<"Forecast "<<forecast<<" remaining "<<remain<<"\n";if(forecast>=remain)return 3;
 #pragma omp parallel num_threads(2)
 {int id=omp_get_thread_num();Moment m;
 #pragma omp for schedule(static)
 for(size_t i=N4+block;i<q.size();i++){Act a=apply(b,q,i,1);q[i]=rounded(a,zn,dd);m.add(weight(b.rows[i]),q[i],a);}cross[id].join(m);}
 cross[0].join(cross[1]);check(cross[0],c.part[1]);ofstream f("B.tsv");for(size_t i=N4;i<q.size();i++){auto r=b.rows[i];f<<(((K)r.m<<48)|r.t)<<" "<<q[i]<<"\n";}f.close();assert(system("sha256sum B.tsv > B.sha256")==0);cerr<<"Frozen B "<<N5<<" rows, cross exact\n";
 Moment rev[2],self[2];
 #pragma omp parallel num_threads(2)
 {int id=omp_get_thread_num();Moment m,t;
 #pragma omp for schedule(static)
 for(size_t i=0;i<N4;i++)m.add(weight(b.rows[i]),q[i],apply(b,q,i,0));
 #pragma omp for schedule(static)
 for(size_t i=N4;i<q.size();i++)t.add(weight(b.rows[i]),q[i],apply(b,q,i,2));
 rev[id].join(m);self[id].join(t);}
 rev[0].join(rev[1]);self[0].join(self[1]);check(rev[0],c.part[0]);check(self[0],c.part[2]);assert(rev[0].m0==cross[0].m0&&rev[0].m1==cross[0].m1&&self[0].norm==cross[0].norm&&self[0].norm>0);
 ofstream o("moments.json");o<<"{\"L\":"<<L<<",\"cross\":";writeMoment(o,cross[0]);o<<",\"reverse\":";writeMoment(o,rev[0]);o<<",\"self\":";writeMoment(o,self[0]);o<<"}\n";o.close();cerr<<"All exact cross/reverse/self moments verified\n";return 0;
}
int main(){omp_set_dynamic(0);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=5;j++)fac[j]=fac[j-1]*j;coeffs();return run();}
