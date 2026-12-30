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
#include <gmpxx.h>
#include <omp.h>
using namespace std; using cpp_int=mpz_class;
using U=uint32_t; using K=uint64_t; using I=int64_t;
struct Perm{array<int,8> p;};
struct Sym{int rep,sz; vector<Perm> perms; vector<int> hop;};
array<Sym,256> sym; vector<int> reps;
K transform(K t,const Perm& p){K u=0;for(int j=0;j<8;j++)u|=((t>>(5*j))&31u)<<(5*p.p[j]);return u;}
K canon(int m,K t){K u=UINT64_MAX;for(auto &p:sym[m].perms)u=min(u,transform(t,p));return u;}
K key(int m,K t){return ((K)sym[m].rep<<40)|canon(m,t);}
int pop(int m){return __builtin_popcount((unsigned)m);}
void init(){
 vector<Perm> ps;for(int s:{1,-1})for(int a=0;a<8;a++){Perm p;for(int i=0;i<8;i++)p.p[i]=(a+s*i+8)%8;ps.push_back(p);}
 for(int m=0;m<256;m++)if(pop(m)==4){
  vector<int> ms;int rep=256;for(auto&p:ps){int mm=0;for(int j=0;j<8;j++)if(m&(1<<j))mm|=1<<p.p[j];ms.push_back(mm);rep=min(rep,mm);}
  auto &z=sym[m];z.rep=rep;for(int j=0;j<16;j++)if(ms[j]==rep)z.perms.push_back(ps[j]);sort(ms.begin(),ms.end());z.sz=unique(ms.begin(),ms.end())-ms.begin();if(rep==m)reps.push_back(m);
  for(int j=0;j<8;j++){int h=(j+1)%8;for(auto [a,b]:{pair(j,h),pair(h,j)})if((m&(1<<a))&&!(m&(1<<b))){int tmp=m^(1<<a),sg=(j==7?-1:1)*((pop(m&((1<<a)-1))+pop(tmp&((1<<b)-1)))%2?-1:1);assert(sg==1);z.hop.push_back(tmp|(1<<b));}}
 }
}
struct Row{K t;uint8_t m,r,w;};
uint64_t fac[21];
uint64_t tf(K t){uint64_t a=1;for(int h=0;h<8;h++)a*=fac[(t>>(5*h))&31];return a;}
template<class F> void en(int M,F func){
 auto rec=[&](auto self,int pos,int n,K t,int r)->void{
  if(pos==7){t|=(K)n<<35;for(int m:reps){if(canon(m,t)!=t)continue;K seen[16];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint8_t)m,(uint8_t)r,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(5*pos)),r);
 };
 for(int r=0;r<=M;r++)rec(rec,0,r,0,r);
}
struct Basis{int M;vector<Row> rows;unordered_map<K,U> idx;uint64_t expanded=0;
 Basis(int m):M(m){if(m>=14){rows.reserve(m>=19?10000000:7200000);idx.reserve(m>=19?10000000:7200000);}en(m,[&](Row r){U i=rows.size();rows.push_back(r);assert(idx.emplace(((K)r.m<<40)|r.t,i).second);expanded+=r.w;});uint64_t expected=70;for(int j=1;j<=8;j++)expected=expected*(m+j)/j; // avoid intermediate division truncation when initial70 factor; binomial recurrence exact
 assert(expanded==expected);cerr<<"basis "<<m<<" rows "<<rows.size()<<" expanded "<<expanded<<"\n";}
 U get(int m,K t)const{return idx.at(key(m,t));}
};
vector<I> readq(string path){ifstream in(path);if(!in)throw runtime_error("read "+path);vector<I> q;char c;while(in.get(c))if(c=='"'){string s;getline(in,s,'"');q.push_back(stoll(s));}return q;}
void writeq(string path,const vector<I>& q){ofstream o(path);o<<"[";for(size_t i=0;i<q.size();i++){if(i)o<<",";o<<"\""<<q[i]<<"\"";}o<<"]";}
I apply(const Basis& b,const vector<I>& x,Row r) {
 int k=r.r;I q=k<=b.M?x[b.get(r.m,r.t)]:0,v=(4*k-18)*q;
 if(k<=b.M)for(int j:sym[r.m].hop)v-=4*x[b.get(j,r.t)];
 for(int h=0;h<8;h++){int n=(r.t>>(5*h))&31,s=(r.m&(1<<h))?3:-3;K d=1ull<<(5*h);if(n)v-=I(s)*n*x[b.get(r.m,r.t-d)];if(k<b.M)v-=I(s)*x[b.get(r.m,r.t+d)];}
 return v;
}
int main(){
 omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=20;j++)fac[j]=fac[j-1]*j;
 assert(fac[20]==2432902008176640000ULL);
 Basis b(18),z(19);
 string parent=getenv("AP8_PARENT_DIR")?getenv("AP8_PARENT_DIR"):"/tmp/ap8_m18";
 auto q=readq(parent+"/q18.json");assert(q.size()==b.rows.size());
 for(I x:q)assert(abs(x)<=1000000000000LL);
 vector<I> aq(z.rows.size());
 // read-only basis tables, deterministic output row order.
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<z.rows.size();i++){I v=apply(b,q,z.rows[i]);assert(abs(v)<(1LL<<56));aq[i]=v;}
 writeq("bank19.json",aq);
 cerr<<"Aq frozen "<<aq.size()<<" rows\n";
 array<array<cpp_int,6>,21> sums{};
 array<uint64_t,21> count{},expanded{};
 ofstream bank("bank20.json");bank<<"["; bool first=true; I maxA2=0;
 en(20,[&](Row r){
   int k=r.r;I x=k<=18?q[b.get(r.m,r.t)]:0,v=k<=19?aq[z.get(r.m,r.t)]:0,u=apply(z,aq,r);
   assert(abs(u)<(1LL<<60));maxA2=max(maxA2,abs(u));
   uint64_t f=tf(r.t);assert(fac[20]%f==0);cpp_int w=cpp_int(fac[20]/f)*r.w; // exact >uint64
   sums[k][0]+=w*x*x;sums[k][1]+=w*x*v;sums[k][2]+=w*v*v;sums[k][3]+=w*v*u;sums[k][4]+=w*u*u;sums[k][5]+=w*x*u;
   count[k]++;expanded[k]+=r.w;
   if(!first)bank<<",";first=false;bank<<"\""<<u<<"\"";
 });
 bank<<"]";bank.close();
 array<cpp_int,6> total{};uint64_t cnt=0,exp=0;
 ofstream o("moments.json");
 o<<"{\"ranks\":[";
 for(int k=0;k<=20;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<count[k]<<",\"expanded\":"<<expanded[k]<<",\"moments\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";total[j]+=sums[k][j];}o<<"]}";cnt+=count[k];exp+=expanded[k];}
 o<<"],\"totalRows\":"<<cnt<<",\"expanded\":"<<exp<<",\"maxAbsA2\":"<<maxA2<<",\"moments\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<total[j]<<"\"";}o<<"]}\n";
 assert(total[2]==total[5]&&sums[20][0]==0&&sums[20][1]==0&&sums[20][2]==0&&sums[20][3]==0&&sums[20][4]>0);
 cerr<<"full M20 complete rows "<<cnt<<" expanded "<<exp<<"\n";
}
