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
constexpr int M=4,STEPS=160;constexpr uint64_t CAP=1536ull*1024*1024,LCAP=80000000;
cpp_int big(W x){uint64_t a[2]={(uint64_t)x,(uint64_t)(x>>64)};cpp_int z;mpz_import(z.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,a);return z;}
cpp_int bsign(J x){return x<0?-big(W(-x)):big(W(x));}
double clocksec(){timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
F powq(F x,int n){F r=1;for(int i=0;i<n;i++)r*=x;return r;}
F pol[2][5][5];I pl[2][5][5],L;double pd[2][5][5];I maxPL;
void coeffs(){
 cpp_int common=1;
 for(int si=0;si<2;si++){F d=F(si?3:-3,4);for(int r=0;r<=4;r++)for(int s=0;s<=4;s++){F p=0;for(int l=0;l<=min(r,s);l++)p+=powq(d,r-l)*powq(-d,s-l)/F(fac[l]*fac[r-l]*fac[s-l]);p*=fac[r];p.canonicalize();pol[si][r][s]=p;mpz_lcm(common.get_mpz_t(),common.get_mpz_t(),p.get_den().get_mpz_t());}}
 assert(common.fits_slong_p()&&common>0);L=common.get_si();maxPL=0;
 for(int si=0;si<2;si++)for(int r=0;r<=4;r++)for(int s=0;s<=4;s++){F p=pol[si][r][s];assert(p/F(fac[r])==pol[1-si][s][r]/F(fac[s]));assert(common%p.get_den()==0);cpp_int z=p.get_num()*(common/p.get_den());assert(z.fits_slong_p());pl[si][r][s]=z.get_si();assert(pl[si][r][s]!=INT64_MIN);maxPL=max(maxPL,abs(pl[si][r][s]));pd[si][r][s]=p.get_d();}
 assert(pol[0][0][0]==1&&pol[1][0][0]==1);
 cpp_int bound=cpp_int(4)*240*maxPL*maxPL*cpp_int("1000000000000");assert(bound<(cpp_int(1)<<125));
 ofstream o("overlaps.json");o<<"{\"L\":"<<L<<",\"maxPL\":"<<maxPL<<",\"hopRowBound\":\""<<bound<<"\",\"P\":[";for(int si=0;si<2;si++){if(si)o<<",";o<<"[";for(int r=0;r<=4;r++){if(r)o<<",";o<<"[";for(int s=0;s<=4;s++){if(s)o<<",";o<<"\""<<pol[si][r][s].get_str()<<"\"";}o<<"]";}o<<"]";}o<<"]}\n";
 cerr<<"Exact Weyl P reverse/factorial checks PASS L "<<L<<" maxPL "<<maxPL<<" signed128 row bound "<<bound<<"\n";
}
uint64_t choose(int a,int b){uint64_t v=1;for(int i=1;i<=b;i++)v=v*(a-i+1)/i;return v;}
struct Basis{
 vector<Row>rows;unordered_map<K,U>ordinal;array<int,65536>ri;vector<U>direct;uint64_t expanded=0;size_t span;
 Basis(){ri.fill(-1);assert(reps.size()==440);for(size_t i=0;i<reps.size();i++)ri[reps[i]]=i;span=choose(20,16);assert(span==4845);ordinal.reserve(span*2);
 auto rec=[&](auto self,int pos,int n,K t)->void{if(pos==15){K q=t|(K(n)<<45);U i=ordinal.size();assert(ordinal.emplace(q,i).second);return;}for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|(K(j)<<(3*pos)));};for(int r=0;r<=M;r++)rec(rec,0,r,0);assert(ordinal.size()==span);
 direct.assign(span*440,UINT32_MAX);rows.reserve(1950974);en(M,[&](Row r){size_t slot=size_t(ri[r.m])*span+ordinal.at(r.t);assert(direct[slot]==UINT32_MAX);direct[slot]=rows.size();rows.push_back(r);expanded+=r.w;});assert(rows.size()==1950974&&expanded==62355150);
 }
 U get(int m,K t)const{int mr=sym[m].rep;assert(ri[mr]>=0);size_t slot=size_t(ri[mr])*span+ordinal.at(canon(m,t));U i=direct[slot];assert(i!=UINT32_MAX);return i;}
};
template<class FN> void edges(Row r,FN fn){
 int m=r.m;K t=r.t;
 for(int h=0;h<16;h++){int n=(t>>(3*h))&7,s=(m&(1<<h))?1:-1;K d=1ull<<(3*h);if(n)fn(m,t-d,0,-3*s*n,0,0,0.);if(r.r<M)fn(m,t+d,0,-3*s,0,0,0.);}
 for(int mp:sym[m].hop){unsigned out=(m^mp)&m,inn=(m^mp)&mp;assert(pop(out)==1&&pop(inn)==1);int j=__builtin_ctz(out),k=__builtin_ctz(inn);assert((j+1)%16==k||(k+1)%16==j);
 int rj=(t>>(3*j))&7,rk=(t>>(3*k))&7,sp=r.r-rj-rk;assert(sp>=0&&sp<=4);K clear=t&~((7ull<<(3*j))|(7ull<<(3*k)));
 for(int sj=0;sj<=M-sp;sj++)for(int sk=0;sk<=M-sp-sj;sk++){K u=clear|(K(sj)<<(3*j))|(K(sk)<<(3*k));I a=pl[0][rj][sj],b=pl[1][rk][sk];fn(mp,u,1,0,a,b,pd[0][rj][sj]*pd[1][rk][sk]);}
 }
}
struct Census{uint64_t links=0,hop=0,ons=0,self=0,dup=0,zero=0,phop=0,pons=0,physicalHops=0;array<uint64_t,5>rows{},expanded{};double seconds=0;uint64_t mem=0;};
Census preflight(const Basis& b){
 auto ts=clocksec();Census c;
 for(int m=0;m<65536;m++)if(pop(m)==8)for(int mp:sym[m].hop){assert(find(sym[mp].hop.begin(),sym[mp].hop.end(),m)!=sym[mp].hop.end());c.physicalHops++;}assert(c.physicalHops==109824);
 for(size_t i=0;i<b.rows.size();i++){auto r=b.rows[i];c.rows[r.r]++;c.expanded[r.r]+=r.w;array<U,272> targets{};size_t ct=0;edges(r,[&](int m,K t,int kind,I v,I a,I d,double){U j=b.get(m,t);assert(ct<targets.size());targets[ct++]=j;c.links++;if(j==i)c.self++;if(kind){c.hop++;c.phop+=r.w;if(a==0||d==0)c.zero++;}else{c.ons++;c.pons+=r.w;assert(v!=0);}});sort(targets.begin(),targets.begin()+ct);for(size_t j=1;j<ct;j++)if(targets[j]==targets[j-1])c.dup++;}
 assert(c.phop==1408492800ULL&&c.pons==399072960ULL&&c.links==c.hop+c.ons);assert(c.links<UINT32_MAX);
 for(int r=0;r<=4;r++)assert(c.expanded[r]==12870*choose(15+r,15));uint64_t N=b.rows.size();c.mem=12*c.links+4*(N+1)+uint64_t(N)*(16+8+8*8)+16ull*1024*1024+256ull*1024*1024;
 c.seconds=clocksec()-ts;ofstream o("preflight.json");o<<"{\"rows\":"<<N<<",\"expanded\":"<<b.expanded<<",\"links\":"<<c.links<<",\"hopLinks\":"<<c.hop<<",\"phononLinks\":"<<c.ons<<",\"selfLinks\":"<<c.self<<",\"duplicateLinks\":"<<c.dup<<",\"zeroLinks\":"<<c.zero<<",\"physicalHops\":"<<c.physicalHops<<",\"physicalHopLinks\":"<<c.phop<<",\"physicalPhononLinks\":"<<c.pons<<",\"conservativeBytes\":"<<c.mem<<",\"seconds\":"<<setprecision(17)<<c.seconds<<",\"ranks\":[";for(int r=0;r<=4;r++){if(r)o<<",";o<<"{\"r\":"<<r<<",\"rows\":"<<c.rows[r]<<",\"expanded\":"<<c.expanded[r]<<"}";}o<<"]}\n";o.close();
 cerr<<"PREFLIGHT rows "<<N<<" links "<<c.links<<" self "<<c.self<<" duplicates "<<c.dup<<" zeros "<<c.zero<<" memory "<<c.mem<<" seconds "<<c.seconds<<"\n";
 return c;
}
struct Matrix{
 vector<U> off,nb;vector<double> val,diag;size_t N;
 Matrix(const Basis& b,const Census& c):off(b.rows.size()+1),nb(c.links),val(c.links),diag(b.rows.size()),N(b.rows.size()){
 size_t p=0;const double expv=exp(-9./16.);for(size_t i=0;i<N;i++){auto r=b.rows[i];off[i]=p;diag[i]=4.*r.r-63.;double scale0=double(r.w)/tf(r.t);
 edges(r,[&](int m,K t,int kind,I v,I,I,double polprod){U j=b.get(m,t);assert(p<nb.size());auto rr=b.rows[j];double scale1=double(rr.w)/tf(rr.t);nb[p]=j;val[p]=(kind?-4*expv*polprod:double(v)/2)*sqrt(scale0/scale1);assert(isfinite(val[p]));p++;});}off[N]=p;assert(p==nb.size());cerr<<"Single exact CSR allocated, all raw self/duplicate/zero links retained "<<p<<"\n";
 }
 void apply(const vector<double>& x,vector<double>& y)const{
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<N;i++){double v=diag[i]*x[i];for(U j=off[i];j<off[i+1];j++)v+=val[j]*x[nb[j]];y[i]=v;}}
};
double dot(const vector<double>&a,const vector<double>&b){
 double partial[2]={};
 #pragma omp parallel num_threads(2)
 {int t=omp_get_thread_num();size_t l=a.size()*t/2,u=a.size()*(t+1)/2;double v=0;for(size_t i=l;i<u;i++)v+=a[i]*b[i];partial[t]=v;}
 return partial[0]+partial[1];
}
void scale(vector<double>& a,double c){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<a.size();i++)a[i]*=c;}
void axpy(vector<double>&y,const vector<double>&x,double a){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<y.size();i++)y[i]+=a*x[i];}
int propose(){
 Basis b;Census c=preflight(b);if(c.links>LCAP||c.mem>CAP){ofstream o("stop.json");o<<"{\"status\":\"capacity-nonwin\"}\n";return 3;}
 vector<double> warm(b.rows.size(),0.);for(size_t i=0;i<b.rows.size();i++)if(b.rows[i].r==0)warm[i]=sqrt(double(b.rows[i].w));scale(warm,1/sqrt(dot(warm,warm)));
 Matrix A(b,c);size_t n=warm.size();vector<double>prev(n),v=warm,w(n),alpha(STEPS),beta(STEPS);
 const char* dl=getenv("DEADLINE_MONOTONIC");assert(dl);double deadline=stod(dl);
 for(int j=0;j<STEPS;j++){double ts=clocksec();A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);alpha[j]=dot(v,w);axpy(w,v,-alpha[j]);beta[j]=sqrt(dot(w,w));assert(beta[j]>1e-12&&isfinite(beta[j])&&isfinite(alpha[j]));scale(w,1/beta[j]);prev.swap(v);v.swap(w);
 if(j==0){double elapsed=clocksec()-ts,reserve=max(180.,4*c.seconds)+30.,forecast=2*320*elapsed+reserve,remaining=deadline-clocksec();ofstream o("forecast.json");o<<"{\"firstActualStepSeconds\":"<<setprecision(17)<<elapsed<<",\"totalPasses\":319,\"conservativePasses\":320,\"factor\":2,\"exactScoreReserveSeconds\":"<<reserve<<",\"forecastSeconds\":"<<forecast<<",\"remainingSeconds\":"<<remaining<<",\"pass\":"<<(forecast<remaining?"true":"false")<<"}\n";o.close();cerr<<"Measured first actual recurrence "<<elapsed<<"s forecast incl exact reserve "<<forecast<<"s remaining "<<remaining<<"s\n";if(forecast>=remaining){ofstream o("stop.json");o<<"{\"status\":\"time-preflight-nonwin\"}\n";return 3;}}
 if((j+1)%20==0)cerr<<"Lanczos "<<j+1<<"\n";}
 ofstream tr("tridiagonal.txt");tr<<setprecision(17);for(int j=0;j<STEPS;j++)tr<<alpha[j]<<" "<<beta[j]<<"\n";tr.close();assert(system("OPENBLAS_NUM_THREADS=1 python3 diagonalize.py")==0);
 vector<double>coeff(STEPS);ifstream ci("coefficients.txt");for(double &z:coeff)assert(ci>>z);fill(prev.begin(),prev.end(),0.);v=warm;vector<double>out(n,0.);
 for(int j=0;j<STEPS;j++){axpy(out,v,coeff[j]);if(j+1==STEPS)break;A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);axpy(w,v,-alpha[j]);scale(w,1/beta[j]);prev.swap(v);v.swap(w);}
 double mx=0;for(size_t i=0;i<n;i++){auto r=b.rows[i];out[i]*=sqrt(double(tf(r.t))/r.w);assert(isfinite(out[i]));mx=max(mx,abs(out[i]));}assert(mx>0);ofstream q("q.tsv");for(size_t i=0;i<n;i++){auto r=b.rows[i];I v=llround(out[i]/mx*1e12);assert(abs(v)<=1000000000000LL);q<<(((K)r.m<<48)|r.t)<<" "<<v<<"\n";}q.close();cerr<<"Sole frozen displaced M4 integer trial "<<n<<" rows\n";return 0;
}
void exact(){
 Basis b;vector<I>q(b.rows.size());ifstream f("q.tsv");for(size_t i=0;i<q.size();i++){K k;assert(f>>k>>q[i]);auto r=b.rows[i];assert(k==(((K)r.m<<48)|r.t)&&abs(q[i])<=1000000000000LL);}K extra;assert(!(f>>extra));
 array<cpp_int,5>N{},M0{},M1{};array<uint64_t,5>rows{},exp{};uint64_t hops=0,ons=0,phop=0,pons=0;J bound=J(4)*240*J(maxPL)*maxPL*1000000000000LL;assert(bound>0&&W(bound)<(W(1)<<125));
 for(size_t i=0;i<q.size();i++){auto r=b.rows[i];I u=q[i];J v0=J(2)*(4*r.r-63)*u,v1=0;
 edges(r,[&](int m,K t,int kind,I v,I a,I d,double){I z=q[b.get(m,t)];if(kind){v1-=J(4)*a*d*z;hops++;phop+=r.w;}else{v0+=J(v)*z;ons++;pons+=r.w;}});
 assert(v1>=-bound&&v1<=bound&&v0>-(J(1)<<62)&&v0<(J(1)<<62));uint64_t facprod=tf(r.t);assert(24%facprod==0);cpp_int weight=uint64_t(r.w)*(24/facprod);N[r.r]+=weight*u*u;M0[r.r]+=weight*u*bsign(v0);M1[r.r]+=weight*u*bsign(v1);rows[r.r]++;exp[r.r]+=r.w;
 }
 assert(phop==1408492800ULL&&pons==399072960ULL);
 ofstream o("moments.json");o<<"{\"L\":"<<L<<",\"hopLinks\":"<<hops<<",\"phononLinks\":"<<ons<<",\"physicalHopLinks\":"<<phop<<",\"physicalPhononLinks\":"<<pons<<",\"ranks\":[";cpp_int n=0,m0=0,m1=0;
 for(int r=0;r<=4;r++){if(r)o<<",";n+=N[r];m0+=M0[r];m1+=M1[r];assert(exp[r]==12870*choose(15+r,15));o<<"{\"r\":"<<r<<",\"rows\":"<<rows[r]<<",\"expanded\":"<<exp[r]<<",\"N\":\""<<N[r]<<"\",\"M0\":\""<<M0[r]<<"\",\"M1\":\""<<M1[r]<<"\"}";}
 assert(n>0);o<<"],\"N\":\""<<n<<"\",\"M0\":\""<<m0<<"\",\"M1\":\""<<m1<<"\"}\n";cerr<<"Exact complete physical displaced Rayleigh split N/M0/M1 PASS\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_dynamic(0);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=5;j++)fac[j]=fac[j-1]*j;coeffs();if(string(argv[1])=="propose")return propose();if(string(argv[1])=="exact"){exact();return 0;}return 2;}
