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
struct Data{
 vector<K> Pkeys,Qkeys;vector<U> po,bo;vector<Edge>pe,be;vector<I>diag;Map Pmap,Qmap;
 Data(uint64_t P,uint64_t Q):Pmap(pow2(2*P)),Qmap(pow2(2*Q)){Pkeys.reserve(P);Qkeys.reserve(Q);}
};
void construct(Data&d,const vector<int>&es,uint64_t P,uint64_t Q,uint64_t EPP,uint64_t EPQ){
 for(int e:es){I suff[8]={};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);
  auto rec=[&](auto self,int j,I budget,K t)->void{if(j==7){K k=(K(e)<<49)|t;auto [idx,ok]=d.Pmap.insert(k);assert(ok&&idx==d.Pkeys.size());d.Pkeys.push_back(k);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=budget)self(self,j+1,budget-v,t|(K(r)<<(7*j)));}};rec(rec,0,par[e].B,0);
 }
 assert(d.Pkeys.size()==P);d.po.reserve(P+1);d.bo.reserve(P+1);d.pe.reserve(EPP);d.be.reserve(EPQ);d.diag.reserve(P);
 for(K k:d.Pkeys){int e=k>>49;K t=k&PMASK;I dg=par[e].shi;for(int j=0;j<7;j++)dg+=Wi[j]*((t>>(7*j))&127);d.diag.push_back(dg);d.po.push_back(d.pe.size());d.bo.push_back(d.be.size());
  neighbors(k,[&](K z,I a,int kind,int j,int rr){U ip=d.Pmap.find(z);if(ip!=UINT32_MAX)d.pe.push_back({ip,a});else{auto [iq,ok]=d.Qmap.insert(z);if(ok){assert(iq==d.Qkeys.size()&&d.Qkeys.size()<Q);d.Qkeys.push_back(z);}d.be.push_back({iq,a});}});
 }
 d.po.push_back(d.pe.size());d.bo.push_back(d.be.size());assert(d.Qkeys.size()==Q&&d.pe.size()==EPP&&d.be.size()==EPQ);
}
template<class Fun>void electronQ(const Data&d,U i,Fun fn){
 K k=d.Qkeys[i];int e=k>>49;K t=k&PMASK;
 for(int b=0;b<6;b++)if((e>>b&3)==1||(e>>b&3)==2){K z=(K(e^(3<<b))<<49)|t;U j=d.Qmap.find(z);if(j!=UINT32_MAX)fn(j,b);}
}
struct Components{
 vector<U> vertices,off,compOf;vector<uint8_t>pos;vector<uint64_t>foff;array<uint64_t,36>hist{};uint64_t edges=0,slots=0;string sha;
 Components(const Data&d){
  size_t Q=d.Qkeys.size();vertices.reserve(Q);compOf.assign(Q,UINT32_MAX);pos.resize(Q);off.push_back(0);foff.push_back(0);
  vector<U> order(Q);iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](U a,U b){return d.Qkeys[a]<d.Qkeys[b];});
  Sha h;
  for(U root:order){if(compOf[root]!=UINT32_MAX)continue;U cid=off.size()-1;vector<U>g{root};compOf[root]=cid;
   for(size_t z=0;z<g.size();z++){vector<U>nb;electronQ(d,g[z],[&](U j,int){nb.push_back(j);});sort(nb.begin(),nb.end(),[&](U a,U b){return d.Qkeys[a]<d.Qkeys[b];});
    for(U j:nb){if(compOf[j]==UINT32_MAX){compOf[j]=cid;g.push_back(j);}else assert(compOf[j]==cid);}
   }
   sort(g.begin(),g.end(),[&](U a,U b){return d.Qkeys[a]<d.Qkeys[b];});assert(g.size()<=35&&g.front()==root);
   hist[g.size()]++;slots+=g.size()*(g.size()+1)/2;foff.push_back(slots);
   string line="C";for(size_t i=0;i<g.size();i++){pos[g[i]]=i;vertices.push_back(g[i]);line+=" "+to_string(d.Qkeys[g[i]]);}line+="\n";h.add(line);
   for(U i:g){vector<pair<K,int>>ed;electronQ(d,i,[&](U j,int bond){assert(compOf[j]==cid);if(d.Qkeys[j]>d.Qkeys[i])ed.emplace_back(d.Qkeys[j],bond);});sort(ed.begin(),ed.end());for(auto [key,bond]:ed){h.add("E "+to_string(d.Qkeys[i])+" "+to_string(key)+" "+to_string(bond)+"\n");edges++;}}
   off.push_back(vertices.size());
  }
  assert(vertices.size()==Q&&slots<=59286762ULL);sha=h.finish();
 }
 size_t count()const{return off.size()-1;}
};
struct Mat{
 const Data&d;const Components&c;const vector<double>&fac;size_t P,Q;double invL;vector<double>tmp0,tmp1,tmp2;
 Mat(const Data&dd,const Components&cc,const vector<double>&ff):d(dd),c(cc),fac(ff),P(d.Pkeys.size()),Q(d.Qkeys.size()),invL(1./L),tmp0(Q),tmp1(Q),tmp2(Q){}
 void solveBlock(size_t ci,double *x)const{
  size_t off=c.off[ci],m=c.off[ci+1]-off;const double*l=&fac[c.foff[ci]];
  for(size_t i=0;i<m;i++){for(size_t j=0;j<i;j++)x[i]-=l[i*(i+1)/2+j]*x[j];x[i]/=l[i*(i+1)/2+i];}
  for(int i=int(m)-1;i>=0;i--){for(size_t j=i+1;j<m;j++)x[i]-=l[j*(j+1)/2+i]*x[j];x[i]/=l[i*(i+1)/2+i];}
 }
 void apply(const vector<double>&x,vector<double>&y){
  #pragma omp parallel num_threads(2)
  {
   int th=omp_get_thread_num();auto &tmp=th==0?tmp0:tmp1;fill(tmp.begin(),tmp.end(),0.);
   size_t l=P*th/2,u=P*(th+1)/2;
   for(size_t i=l;i<u;i++){double v=double(d.diag[i])*invL*x[i];for(U j=d.po[i];j<d.po[i+1];j++)v-=double(d.pe[j].f)*invL*x[d.pe[j].j];y[i]=v;double xx=x[i]*invL;for(U j=d.bo[i];j<d.bo[i+1];j++)tmp[d.be[j].j]+=double(d.be[j].f)*xx;}
   #pragma omp barrier
   #pragma omp for schedule(static)
   for(size_t ci=0;ci<c.count();ci++){double a[35];size_t start=c.off[ci],m=c.off[ci+1]-start;for(size_t j=0;j<m;j++){U i=c.vertices[start+j];a[j]=tmp0[i]+tmp1[i];}solveBlock(ci,a);for(size_t j=0;j<m;j++)tmp2[c.vertices[start+j]]=a[j];}
   #pragma omp barrier
   for(size_t i=l;i<u;i++){double v=0;for(U j=d.bo[i];j<d.bo[i+1];j++)v+=double(d.be[j].f)*tmp2[d.be[j].j];y[i]-=v*invL;}
  }
 }
};
double dot(const vector<double>&a,const vector<double>&b){double p[2]={};
 #pragma omp parallel num_threads(2)
 {int t=omp_get_thread_num();size_t l=a.size()*t/2,u=a.size()*(t+1)/2;double x=0;for(size_t i=l;i<u;i++)x+=a[i]*b[i];p[t]=x;}return p[0]+p[1];}
bool solveCG(Mat&A,const vector<double>&pre,vector<I>&out){
 size_t P=A.P;vector<double>x(P),r(P,1.),z(P),p(P),Ap(P);
 for(size_t i=0;i<P;i++){if(!(pre[i]>0&&isfinite(pre[i])))return false;z[i]=r[i]/pre[i];p[i]=z[i];}
 double rz=dot(r,z),target=sqrt(double(P))*1e-10,rr=1;bool ok=false;int iterations=0;
 for(int j=0;j<5000;j++){A.apply(p,Ap);double den=dot(p,Ap);if(!(den>0&&isfinite(den)&&rz>0&&isfinite(rz))){cerr<<"CG nonpositive direction step "<<j<<" den "<<den<<"\n";return false;}double alpha=rz/den;
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++){x[i]+=alpha*p[i];r[i]-=alpha*Ap[i];}
  rr=sqrt(dot(r,r));iterations=j+1;if(j%50==0)cerr<<"CG iter "<<iterations<<" residual "<<rr<<"\n";if(rr<=target){ok=true;break;}
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++)z[i]=r[i]/pre[i];double nr=dot(r,z),beta=nr/rz;rz=nr;
  #pragma omp parallel for schedule(static)
  for(size_t i=0;i<P;i++)p[i]=z[i]+beta*p[i];
 }
 if(!ok){cerr<<"CG maxiter failure residual "<<rr<<"\n";return false;}
 A.apply(x,Ap);for(double&v:Ap)v-=1.;double actual=sqrt(dot(Ap,Ap));cerr<<"CG converged iterations "<<iterations<<" recursive "<<rr<<" true "<<actual<<"\n";
 out.resize(P);for(size_t i=0;i<P;i++){double y=x[i]*1e6;if(!(isfinite(y)&&y>0&&y<double(INT64_MAX)))return false;out[i]=(I)nearbyint(y);if(out[i]<=0)return false;}return true;
}
int main(int argc,char**argv){
 assert(argc==2);bool preflight=string(argv[1])=="preflight";assert(preflight||string(argv[1])=="exact");omp_set_num_threads(2);ifstream f("n3-input.txt");f>>L;for(I&x:Wi)f>>x;for(I&x:Ti)f>>x;for(auto&row:Fi)for(I&x:row)f>>x;for(auto&j:costP)for(auto&o:j)for(I&x:o)f>>x;
 int n,ne;uint64_t P,Q,EPP,EPQ;f>>n>>P>>Q>>EPP>>EPQ>>ne;assert(n==3&&P==1244326&&Q==3293709&&EPP==7362746&&EPQ==3947309&&ne==35&&P<=PCAP&&Q<=QCAP);
 vector<int>es;for(int i=0;i<ne;i++){int e;f>>e;auto&z=par[e];f>>z.B>>z.phi>>z.shi>>z.den>>z.base;for(auto&x:z.ae)f>>x;for(auto*ar:{&z.cost,&z.au,&z.ad})for(auto&row:*ar)for(auto&v:row)f>>v;es.push_back(e);assert(__builtin_popcount((unsigned)e)==3&&z.phi>0&&z.den>0);}assert(f);
 for(int e:es)for(int j=0;j<6;j++)if((e>>j&3)==1||(e>>j&3)==2){int ep=e^(3<<j);assert(par[ep].phi>0);assert(par[e].ae[j]*L*par[e].phi==Z(Ti[j])*par[ep].phi*par[e].den);}
 Data d(P,Q);construct(d,es,P,Q,EPP,EPQ);Components c(d);
 uint64_t mem=1524431280ULL+8*c.slots+64*Q+256*1024*1024;assert(mem<=uint64_t(3.5*1024*1024*1024)&&c.slots<=59286762ULL);
 cerr<<"components "<<c.count()<<" edges "<<c.edges<<" slots "<<c.slots<<" sha "<<c.sha<<" bytes "<<mem<<"\n";
 if(preflight){ofstream o("component-preflight.json");o<<"{\"P\":"<<P<<",\"Qc\":"<<Q<<",\"EPP\":"<<EPP<<",\"EPQ\":"<<EPQ<<",\"components\":"<<c.count()<<",\"internalEdges\":"<<c.edges<<",\"packedSlots\":"<<c.slots<<",\"conservativeBytes\":"<<mem<<",\"componentSHA\":\""<<c.sha<<"\",\"histogram\":[";for(int j=1;j<=35;j++){if(j>1)o<<",";o<<c.hist[j];}o<<"]}\n";return 0;}
 assert(c.sha=="c70b031e3c7d1c672183c79a8042e845df840a515497a6b6ae7e9b521e7e29e7"&&c.slots==5278241&&c.edges==963450&&c.count()==2384351);
 // Exact D_i, conservative full Q lower with all crossing contributions.
 vector<Z>Dq(Q);for(size_t i=0;i<Q;i++){K k=d.Qkeys[i];int e=k>>49;K t=k&PMASK;auto&pa=par[e];Z z=pa.base;for(int j=0;j<7;j++)z+=pa.cost[j][(t>>(7*j))&127];assert(z*1000>Z(184)*pa.den);
  neighbors(k,[&](K x,I a,int kind,int j,int r){if(d.Pmap.find(x)!=UINT32_MAX)z+=kind==0?pa.ae[j]:kind==1?pa.ad[j][r]:pa.au[j][r];});assert(z>0);Dq[i]=move(z);
 }
 cerr<<"Q exact denominators done\n";
 // Packed numerical Cholesky, exact rational D and restored edges used as source.
 vector<double>fac(c.slots);
 for(size_t ci=0;ci<c.count();ci++){size_t start=c.off[ci],m=c.off[ci+1]-start;double A[35][35]={};
  for(size_t i=0;i<m;i++){U u=c.vertices[start+i];int e=d.Qkeys[u]>>49;F dd(Dq[u],par[e].den);dd.canonicalize();A[i][i]=dd.get_d();
   electronQ(d,u,[&](U v,int bond){assert(c.compOf[v]==ci);size_t j=c.pos[v];int ep=d.Qkeys[v]>>49;F a(Ti[bond],L),ratio(par[ep].phi,par[e].phi);a.canonicalize();ratio.canonicalize();F ar=a*ratio;A[i][i]+=ar.get_d();A[i][j]-=a.get_d();});
  }
  double*l=&fac[c.foff[ci]];for(size_t i=0;i<m;i++)for(size_t j=0;j<=i;j++){double z=A[i][j];for(size_t k=0;k<j;k++)z-=l[i*(i+1)/2+k]*l[j*(j+1)/2+k];if(i==j){if(!(z>0&&isfinite(z))){cerr<<"Cholesky pivot nonpositive\n";ofstream fail("certificate.json");fail<<"{\"n\":3,\"status\":\"Cholesky-nonwin\"}\n";return 0;}l[i*(i+1)/2+j]=sqrt(z);}else l[i*(i+1)/2+j]=z/l[j*(j+1)/2+j];}
 }
 cerr<<"packed Cholesky complete\n";vector<double>pre(P);for(size_t i=0;i<P;i++)pre[i]=double(d.diag[i])/L;
 vector<I>q;Mat A(d,c,fac);if(!solveCG(A,pre,q)){ofstream o("certificate.json");o<<"{\"n\":3,\"status\":\"fixed-CG-nonwin\",\"componentSHA\":\""<<c.sha<<"\"}\n";return 0;}
 Sha qhash;ofstream qf("witness-n3.txt");for(I v:q){string line=to_string(v)+"\n";qf<<line;qhash.add(line);}qf.close();string qsha=qhash.finish();cerr<<"sole witness frozen SHA "<<qsha<<"\n";
 vector<Z>qs(Q);for(size_t i=0;i<P;i++)for(U j=d.bo[i];j<d.bo[i+1];j++)qs[d.be[j].j]+=Z(d.be[j].f)*q[i];
 // Exact upper action with residual lift. Work per component, use exact C row rational units.
 array<Z,128> common,ratioDen,bareDen;for(int e:es){Z h;mpz_lcm(h.get_mpz_t(),par[e].den.get_mpz_t(),Z(200).get_mpz_t());common[e]=h;ratioDen[e]=h/par[e].den;bareDen[e]=h/L;}
 Z maxAlpha=0;uint64_t positiveLift=0;Sha yhash;
 for(size_t ci=0;ci<c.count();ci++){size_t start=c.off[ci],m=c.off[ci+1]-start;double approx[35];for(size_t j=0;j<m;j++)approx[j]=qs[c.vertices[start+j]].get_d();A.solveBlock(ci,approx);
  array<Z,35>y,rr,dp;Z alpha=0;
  for(size_t j=0;j<m;j++){double z=ceil(double(SCALE)*max(0.,approx[j]));assert(isfinite(z)&&z>=0);mpz_set_d(y[j].get_mpz_t(),z);}
  for(size_t j=0;j<m;j++){U i=c.vertices[start+j];int e=d.Qkeys[i]>>49;Z df=Dq[i]*ratioDen[e];Z cy=df*y[j];dp[j]=df*par[e].phi;
   electronQ(d,i,[&](U v,int bond){size_t k=c.pos[v];Z weighted=par[e].ae[bond]*ratioDen[e];Z bare=(common[e]*Ti[bond])/L;assert((common[e]*Ti[bond])%L==0);cy+=weighted*y[j]-bare*y[k];});
   rr[j]=qs[i]*SCALE*common[e]-cy;if(rr[j]>0){Z a;mpz_cdiv_q(a.get_mpz_t(),rr[j].get_mpz_t(),dp[j].get_mpz_t());alpha=max(alpha,a);}
  }
  if(alpha>0)positiveLift++;maxAlpha=max(maxAlpha,alpha);
  for(size_t j=0;j<m;j++){U i=c.vertices[start+j];int e=d.Qkeys[i]>>49;y[j]+=alpha*par[e].phi;assert(y[j]>=0&&rr[j]<=alpha*dp[j]);}
  // Direct independent residual check with lifted vector, not only inferred inequality.
  for(size_t j=0;j<m;j++){U i=c.vertices[start+j];int e=d.Qkeys[i]>>49;Z cy=Dq[i]*ratioDen[e]*y[j];electronQ(d,i,[&](U v,int bond){Z bare=(common[e]*Ti[bond])/L;cy+=par[e].ae[bond]*ratioDen[e]*y[j]-bare*y[c.pos[v]];});assert(cy>=qs[i]*SCALE*common[e]);}
  for(size_t j=0;j<m;j++){U i=c.vertices[start+j];qs[i]=y[j];yhash.add(to_string(d.Qkeys[i])+" "+y[j].get_str()+"\n");}
 }
 string ysha=yhash.finish();cerr<<"exact inverse-action upper complete SHA "<<ysha<<" lifted "<<positiveLift<<"\n";
 Z minres;bool init=false;uint64_t bad=0;
 for(size_t i=0;i<P;i++){Z v=Z(d.diag[i])*q[i];for(U j=d.po[i];j<d.po[i+1];j++)v-=Z(d.pe[j].f)*q[d.pe[j].j];v*=Z(L)*SCALE;for(U j=d.bo[i];j<d.bo[i+1];j++)v-=Z(d.be[j].f)*qs[d.be[j].j];if(!init||v<minres){minres=v;init=true;}if(v<=0)bad++;}
 ofstream o("certificate.json");o<<"{\"n\":3,\"P\":"<<P<<",\"Qc\":"<<Q<<",\"components\":"<<c.count()<<",\"componentSHA\":\""<<c.sha<<"\",\"witnessSHA\":\""<<qsha<<"\",\"inverseUpperSHA\":\""<<ysha<<"\",\"positiveLiftBlocks\":"<<positiveLift<<",\"maxAlpha\":\""<<maxAlpha<<"\",\"badRows\":"<<bad<<",\"minScaledMargin\":\""<<minres<<"\",\"denominator\":\""<<Z(L)*L*SCALE<<"\",\"status\":\""<<(bad?"exact-row-nonwin":"pass")<<"\"}\n";cerr<<"exact rows bad "<<bad<<" min "<<minres<<"\n";
}
