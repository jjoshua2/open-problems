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
 for(int j=0;j<6;j++)if((e>>j&3)==1||(e>>j&3)==2)fn((K(e^(3<<j))<<49)|t,Ti[j],0,j,0);
 for(int j=0;j<7;j++)if(e>>j&1){int r=(t>>(7*j))&127;K step=1ull<<(7*j);assert(r<=70);
 if(r)fn(k-step,Fi[j][r],1,j,r);
 if(r<70)fn(k+step,Fi[j][r+1],2,j,r);
 }
}
I ceilScaled(const F&v){assert(v>=0);Z num=v.get_num()*SCALE,den=v.get_den(),q;mpz_cdiv_q(q.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());assert(q.fits_slong_p()&&q>=0);return q.get_si();}
struct Sha{
 SHA256_CTX c;string buf;Sha(){SHA256_Init(&c);buf.reserve(1<<20);}
 void add(const string&s){buf+=s;if(buf.size()>1<<20){SHA256_Update(&c,buf.data(),buf.size());buf.clear();}}
 string finish(){SHA256_Update(&c,buf.data(),buf.size());unsigned char x[32];SHA256_Final(x,&c);const char*h="0123456789abcdef";string s;for(auto v:x){s+=h[v>>4];s+=h[v&15];}return s;}
};
struct Mat{
 const vector<U>&po;const vector<Edge>&pe;const vector<U>&bo;const vector<Edge>&be;const vector<I>&diag;
 const vector<U>&mate;const vector<double>&id;const vector<double>&io;
 size_t P,Q;double invL;vector<double>tmp0,tmp1,tmp2;
 Mat(const vector<U>&a,const vector<Edge>&b,const vector<U>&c,const vector<Edge>&d,const vector<I>&e,const vector<U>&m,const vector<double>&x,const vector<double>&y):po(a),pe(b),bo(c),be(d),diag(e),mate(m),id(x),io(y),P(e.size()),Q(m.size()),invL(1./L),tmp0(Q),tmp1(Q),tmp2(Q){}
 void apply(const vector<double>&x,vector<double>&y){
  #pragma omp parallel num_threads(2)
  {
   int th=omp_get_thread_num();auto &tmp=th==0?tmp0:tmp1;fill(tmp.begin(),tmp.end(),0.);
   size_t l=P*th/2,u=P*(th+1)/2;
   for(size_t i=l;i<u;i++){
    double v=double(diag[i])*invL*x[i];
    for(U j=po[i];j<po[i+1];j++)v-=double(pe[j].f)*invL*x[pe[j].j];
    y[i]=v;
    double xx=x[i]*invL;for(U j=bo[i];j<bo[i+1];j++)tmp[be[j].j]+=double(be[j].f)*xx;
   }
   #pragma omp barrier
   size_t ql=Q*th/2,qu=Q*(th+1)/2;
   for(size_t i=ql;i<qu;i++){double z=tmp0[i]+tmp1[i];double v=id[i]*z;if(mate[i]!=UINT32_MAX)v+=io[i]*(tmp0[mate[i]]+tmp1[mate[i]]);tmp2[i]=v;}
   #pragma omp barrier
   for(size_t i=l;i<u;i++){double v=0;for(U j=bo[i];j<bo[i+1];j++)v+=double(be[j].f)*tmp2[be[j].j];y[i]-=v*invL;}
  }
 }
};
double dot(const vector<double>&a,const vector<double>&b){double p[2]={};
 #pragma omp parallel num_threads(2)
 {int t=omp_get_thread_num();size_t l=a.size()*t/2,u=a.size()*(t+1)/2;double x=0;for(size_t i=l;i<u;i++)x+=a[i]*b[i];p[t]=x;}return p[0]+p[1];}
bool solveCG(Mat&A,const vector<double>&pre,vector<I>&out,int n){
 size_t P=A.P;vector<double>x(P),r(P,1.),z(P),p(P),Ap(P);
 for(size_t i=0;i<P;i++){if(!(pre[i]>0&&isfinite(pre[i])))return false;z[i]=r[i]/pre[i];p[i]=z[i];}
 double rz=dot(r,z),target=sqrt(double(P))*1e-10;bool ok=false;int iterations=0;double rr=1;
 for(int j=0;j<5000;j++){
  A.apply(p,Ap);double den=dot(p,Ap);if(!(den>0&&isfinite(den)&&rz>0&&isfinite(rz))){cerr<<"CG nonpositive direction n"<<n<<" step "<<j<<" den "<<den<<"\n";return false;}
  double alpha=rz/den;
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++){x[i]+=alpha*p[i];r[i]-=alpha*Ap[i];}
  rr=sqrt(dot(r,r));iterations=j+1;if(j%50==0)cerr<<"CG n"<<n<<" iter "<<iterations<<" residual "<<rr<<"\n";
  if(rr<=target){ok=true;break;}
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++)z[i]=r[i]/pre[i];
  double nr=dot(r,z),beta=nr/rz;rz=nr;
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++)p[i]=z[i]+beta*p[i];
 }
 if(!ok){cerr<<"CG maxiter failure n"<<n<<" residual "<<rr<<"\n";return false;}
 // Check true residual once, no solve retry.
 A.apply(x,Ap);for(double&v:Ap)v-=1.;double actual=sqrt(dot(Ap,Ap));
 cerr<<"CG converged n"<<n<<" iterations "<<iterations<<" recursive residual "<<rr<<" true residual "<<actual<<"\n";
 out.resize(P);for(size_t i=0;i<P;i++){double y=x[i]*1e6;if(!(isfinite(y)&&y>0&&y<double(INT64_MAX)))return false;out[i]=(I)nearbyint(y);if(out[i]<=0)return false;}
 return true;
}
bool sector(ifstream&f,int n,uint64_t expectedP,uint64_t expectedQ,uint64_t expectPP,uint64_t expectPQ,int ne,ofstream&results){
 vector<int>es;
 for(int i=0;i<ne;i++){int e;f>>e;auto&z=par[e];f>>z.B>>z.phi>>z.shi>>z.den>>z.base;for(auto&x:z.ae)f>>x;for(auto*ar:{&z.cost,&z.au,&z.ad})for(auto&row:*ar)for(auto&v:row)f>>v;es.push_back(e);assert(__builtin_popcount((unsigned)e)==n&&z.phi>0&&z.den>0);}
 assert(f);Map Pmap(pow2(2*expectedP)),Qmap(pow2(2*expectedQ));vector<K>Pkeys,Qkeys;Pkeys.reserve(expectedP);Qkeys.reserve(expectedQ);
 for(int e:es){I suff[8]={};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);
  auto rec=[&](auto self,int j,I budget,K t)->void{if(j==7){K k=(K(e)<<49)|t;auto [idx,ok]=Pmap.insert(k);assert(ok&&idx==Pkeys.size());Pkeys.push_back(k);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=budget)self(self,j+1,budget-v,t|(K(r)<<(7*j)));}};rec(rec,0,par[e].B,0);}
 assert(Pkeys.size()==expectedP);
 vector<U>po,bo;vector<Edge>pe,be;vector<I>diag;po.reserve(expectedP+1);bo.reserve(expectedP+1);pe.reserve(expectPP);be.reserve(expectPQ);diag.reserve(expectedP);
 for(K k:Pkeys){int e=k>>49;K t=k&PMASK;I dg=par[e].shi;for(int j=0;j<7;j++)dg+=Wi[j]*((t>>(7*j))&127);diag.push_back(dg);po.push_back(pe.size());bo.push_back(be.size());
  neighbors(k,[&](K z,I a,int kind,int j,int rr){U ip=Pmap.find(z);if(ip!=UINT32_MAX)pe.push_back({ip,a});else{auto [iq,ok]=Qmap.insert(z);if(ok){assert(iq==Qkeys.size()&&Qkeys.size()<expectedQ);Qkeys.push_back(z);}be.push_back({iq,a});}});
 }
 po.push_back(pe.size());bo.push_back(be.size());assert(Qkeys.size()==expectedQ&&pe.size()==expectPP&&be.size()==expectPQ);
 // Exact conservative Q row denominators including all missing P edges.
 vector<Z>Dq(expectedQ);for(size_t i=0;i<expectedQ;i++){
  K k=Qkeys[i];int e=k>>49;K t=k&PMASK;const auto&pa=par[e];Z d=pa.base;
  for(int j=0;j<7;j++){int r=(t>>(7*j))&127;assert(r<=70);d+=pa.cost[j][r];}
  assert(d*1000>Z(n<3?634:184)*pa.den);
  neighbors(k,[&](K z,I a,int kind,int j,int r){if(Pmap.find(z)!=UINT32_MAX)d+=kind==0?pa.ae[j]:kind==1?pa.ad[j][r]:pa.au[j][r];});
  assert(d>0);Dq[i]=move(d);
 }
 cerr<<"n"<<n<<" Q exact denominators done\n";
 // Matching: descending T, ascending min/max packed keys, both endpoints Qc.
 vector<U> order(expectedQ);iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](U a,U b){return Qkeys[a]<Qkeys[b];});
 vector<U>mate(expectedQ,UINT32_MAX);vector<uint8_t>bond(expectedQ,255);vector<I> weights(Ti,Ti+6);sort(weights.begin(),weights.end(),greater<I>());weights.erase(unique(weights.begin(),weights.end()),weights.end());Sha mhash;vector<uint64_t>mcounts;
 ofstream mf("matching-n"+to_string(n)+".tsv");mf<<"Tscaled\tkeyLow\tkeyHigh\n";
 for(I a:weights){uint64_t count=0;for(U i:order){if(mate[i]!=UINT32_MAX)continue;K k=Qkeys[i];int e=k>>49;K t=k&PMASK;U best=UINT32_MAX;int bj=-1;K bk=UINT64_MAX;
   for(int j=0;j<6;j++)if(Ti[j]==a&&((e>>j&3)==1||(e>>j&3)==2)){K key=(K(e^(3<<j))<<49)|t;if(key<=k)continue;U z=Qmap.find(key);if(z!=UINT32_MAX&&mate[z]==UINT32_MAX&&key<bk){best=z;bj=j;bk=key;}}
   if(best!=UINT32_MAX){mate[i]=best;mate[best]=i;bond[i]=bond[best]=bj;count++;string line=to_string(a)+"\t"+to_string(k)+"\t"+to_string(bk)+"\n";mf<<line;mhash.add(line);}
  }mcounts.push_back(count);
 }
 mf.close();string matchsha=mhash.finish();vector<U>().swap(order);
 // Exact rational inverse and outward entries, plus numeric comparator representation.
 vector<I>idUp(expectedQ),ioUp(expectedQ);vector<double>id(expectedQ),io(expectedQ);
 for(size_t i=0;i<expectedQ;i++){int e=Qkeys[i]>>49;F di(Dq[i],par[e].den);di.canonicalize();assert(di>0);
  U j=mate[i];if(j==UINT32_MAX){F inv=1/di;id[i]=inv.get_d();idUp[i]=ceilScaled(inv);continue;}
  if(j<i)continue;assert(mate[j]==i&&bond[i]==bond[j]);int ep=Qkeys[j]>>49;F dj(Dq[j],par[ep].den);dj.canonicalize();F a(Ti[bond[i]],L),ratio(par[ep].phi,par[e].phi);a.canonicalize();ratio.canonicalize();assert(dj>0&&a>0&&ratio>0);
  F det=di*dj+a*(di/ratio+dj*ratio);assert(det>0);
  F ii=(dj+a/ratio)/det,jj=(di+a*ratio)/det,ij=a/det;
  id[i]=ii.get_d();id[j]=jj.get_d();io[i]=io[j]=ij.get_d();idUp[i]=ceilScaled(ii);idUp[j]=ceilScaled(jj);ioUp[i]=ioUp[j]=ceilScaled(ij);
 }
 vector<Z>().swap(Dq);
 uint64_t pairs=0;for(auto v:mcounts)pairs+=v;cerr<<"n"<<n<<" pairs "<<pairs<<" matchsha "<<matchsha<<" exact inverse ready\n";
 // Release Q/P maps before numeric solve; all literal edges frozen.
 vector<K>().swap(Pmap.keys);vector<U>().swap(Pmap.vals);vector<K>().swap(Qmap.keys);vector<U>().swap(Qmap.vals);
 vector<double>pre(expectedP);double invL=1./L;
 for(size_t i=0;i<expectedP;i++){
  double x=double(diag[i])*invL;
  for(U j=bo[i];j<bo[i+1];j++){U a=be[j].j;double v=double(be[j].f)*invL;x-=v*v*id[a];U b=mate[a];if(b!=UINT32_MAX&&a<b){for(U k=bo[i];k<bo[i+1];k++)if(be[k].j==b){x-=2*v*double(be[k].f)*invL*io[a];break;}}}
  pre[i]=x;
 }
 vector<I>q;
 {Mat A(po,pe,bo,be,diag,mate,id,io);if(!solveCG(A,pre,q,n)){
  results<<"{\"n\":"<<n<<",\"P\":"<<expectedP<<",\"Qc\":"<<expectedQ<<",\"pairs\":"<<pairs<<",\"matchingSHA\":\""<<matchsha<<"\",\"status\":\"fixed-CG-nonwin\"}";return false;}}
 vector<double>().swap(pre);vector<double>().swap(id);vector<double>().swap(io);
 // Freeze sole candidate integer witness before exact row verification.
 Sha qhash;ofstream qf("witness-n"+to_string(n)+".txt");for(I v:q){string line=to_string(v)+"\n";qf<<line;qhash.add(line);}qf.close();string qsha=qhash.finish();
 vector<Z>qs(expectedQ);for(size_t i=0;i<expectedP;i++)for(U j=bo[i];j<bo[i+1];j++)qs[be[j].j]+=Z(be[j].f)*q[i];
 for(size_t i=0;i<expectedQ;i++){U j=mate[i];if(j==UINT32_MAX)qs[i]*=idUp[i];else if(j>i){Z a=qs[i],b=qs[j];qs[i]=Z(idUp[i])*a+Z(ioUp[i])*b;qs[j]=Z(idUp[j])*b+Z(ioUp[j])*a;}}
 Z minres;bool init=false;uint64_t bad=0;
 for(size_t i=0;i<expectedP;i++){
  Z v=Z(diag[i])*q[i];for(U j=po[i];j<po[i+1];j++)v-=Z(pe[j].f)*q[pe[j].j];v*=Z(L)*SCALE;
  for(U j=bo[i];j<bo[i+1];j++)v-=Z(be[j].f)*qs[be[j].j];
  if(!init||v<minres){minres=v;init=true;}if(v<=0)bad++;
 }
 cerr<<"n"<<n<<" exact rows bad "<<bad<<" minres "<<minres<<"\n";
 results<<"{\"n\":"<<n<<",\"P\":"<<expectedP<<",\"Qc\":"<<expectedQ<<",\"EPP\":"<<expectPP<<",\"EPQ\":"<<expectPQ<<",\"pairs\":"<<pairs<<",\"pairCounts\":[";
 for(size_t i=0;i<mcounts.size();i++){if(i)results<<",";results<<mcounts[i];}
 results<<"],\"matchingSHA\":\""<<matchsha<<"\",\"witnessSHA\":\""<<qsha<<"\",\"badRows\":"<<bad<<",\"minScaledMargin\":\""<<minres<<"\",\"denominator\":\""<<Z(L)*L*SCALE<<"\",\"status\":\""<<(bad?"exact-row-nonwin":"pass")<<"\"}";
 return !bad;
}
int main(){omp_set_num_threads(2);ifstream f("proof-input.txt");f>>L;for(I&x:Wi)f>>x;for(I&x:Ti)f>>x;for(auto&row:Fi)for(I&x:row)f>>x;
 for(auto&j:costP)for(auto&o:j)for(I&x:o)f>>x;
 ofstream out("certificate.json");out<<"{\"sectors\":[";bool all=true;
 for(int n=1;n<=3;n++){int id,ne;uint64_t P,Q,EPP,EPQ;f>>id>>P>>Q>>EPP>>EPQ>>ne;assert(id==n&&P<=PCAP&&Q<=QCAP);if(n>1)out<<",";
  if(!sector(f,n,P,Q,EPP,EPQ,ne,out)){all=false;break;}out.flush();
 }
 out<<"],\"allPassed\":"<<(all?"true":"false")<<"}\n";
 return 0;
}
