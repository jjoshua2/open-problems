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
uint64_t fac[7];
cpp_int facG[7];
uint64_t tf(K t){uint64_t a=1;for(int h=0;h<16;h++)a*=fac[(t>>(3*h))&7];return a;}
template<class F> void en(int M,F func){
 auto rec=[&](auto self,int pos,int n,K t,int r)->void{
  if(pos==15){t|=(K)n<<45;for(int m:reps){if(canon(m,t)!=t)continue;K seen[32];int len=0;for(auto&p:sym[m].perms){K a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint16_t)m,(uint8_t)r,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((K)j<<(3*pos)),r);
 };
 for(int r=0;r<=M;r++)rec(rec,0,r,0,r);
}
struct Basis{int M;vector<Row> rows;unordered_map<K,U> idx;uint64_t expanded=0;
 Basis(int m):M(m){if(m==4||m==5){rows.reserve(m==4?2200000:8500000);idx.reserve(m==4?2200000:8500000);}en(m,[&](Row r){U i=rows.size();rows.push_back(r);assert(idx.emplace(((K)r.m<<48)|r.t,i).second);expanded+=r.w;});uint64_t expected=12870;for(int j=1;j<=16;j++)expected=expected*(m+j)/j; // avoid intermediate division truncation when initial12870 factor; binomial recurrence exact
 assert(expanded==expected);cerr<<"basis "<<m<<" rows "<<rows.size()<<" expanded "<<expanded<<"\n";}
 U get(int m,K t)const{return idx.at(key(m,t));}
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
 array<uint64_t,7> rows{},expanded{};en(6,[&](Row r){rows[r.r]++;expanded[r.r]+=r.w;});
 uint64_t n4=0,n5=0,n6=0,e4=0,e5=0,e6=0;for(int k=0;k<=6;k++){n6+=rows[k];e6+=expanded[k];if(k<=5){n5+=rows[k];e5+=expanded[k];}if(k<=4){n4+=rows[k];e4+=expanded[k];}}
 uint64_t a=12870,b=12870,c=12870;for(int j=1;j<=16;j++){a=a*(4+j)/j;b=b*(5+j)/j;c=c*(6+j)/j;}assert(a==e4&&b==e5&&c==e6);
 // Conservative indexed rows and map/node estimate, basis vectors, state tables, buffers, and 2x margin.
 uint64_t mem=2*(n4+n5)*(sizeof(Row)+100+sizeof(I))+192*1024*1024;
 assert(mem<=uint64_t(3.5*1024*1024*1024)&&n5<UINT32_MAX);
 ofstream o("preflight.json");o<<"{\"M4Rows\":"<<n4<<",\"M5Rows\":"<<n5<<",\"M6Rows\":"<<n6<<",\"M4Expanded\":"<<e4<<",\"M5Expanded\":"<<e5<<",\"M6Expanded\":"<<e6<<",\"conservativeBytes\":"<<mem<<",\"ranks\":[";
 for(int k=0;k<=6;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<rows[k]<<",\"expanded\":"<<expanded[k]<<"}";}o<<"]}\n";
}
void exact(){
 Basis b(4),z(5);
 string parent=getenv("AP16_PARENT_DIR")?getenv("AP16_PARENT_DIR"):"/tmp/ap16_center_m4";
 auto q=readq(parent+"/q4.json");assert(q.size()==b.rows.size());
 for(I x:q)assert(abs(x)<=1000000000000LL);
 vector<I> aq(z.rows.size());
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<z.rows.size();i++){I v=apply(b,q,z.rows[i]);assert(abs(v)<(1LL<<55));aq[i]=v;}
 writeq("bank5.json",aq);cerr<<"Aq frozen "<<aq.size()<<" rows\n";
 array<array<cpp_int,6>,7> sums{};array<uint64_t,7> count{},expanded{};
 ofstream bank("bank6.json");bank<<"[";bool first=true;I maxA2=0;
 en(6,[&](Row r){
   int k=r.r;I x=k<=4?q[b.get(r.m,r.t)]:0,v=k<=5?aq[z.get(r.m,r.t)]:0,u=apply(z,aq,r);
   assert(abs(u)<(1LL<<55));maxA2=max(maxA2,abs(u));
   uint64_t f=tf(r.t);assert(fac[6]%f==0);cpp_int w=cpp_int(fac[6]/f)*r.w;
   sums[k][0]+=w*x*x;sums[k][1]+=w*x*v;sums[k][2]+=w*v*v;sums[k][3]+=w*v*u;sums[k][4]+=w*u*u;sums[k][5]+=w*x*u;
   count[k]++;expanded[k]+=r.w;
   if(!first)bank<<",";first=false;bank<<"\""<<u<<"\"";
 });
 bank<<"]";bank.close();
 array<cpp_int,6> total{};uint64_t cnt=0,exp=0;
 ofstream o("moments.json");o<<"{\"ranks\":[";
 for(int k=0;k<=6;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<count[k]<<",\"expanded\":"<<expanded[k]<<",\"moments\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<sums[k][j]<<"\"";total[j]+=sums[k][j];}o<<"]}";cnt+=count[k];exp+=expanded[k];}
 o<<"],\"totalRows\":"<<cnt<<",\"expanded\":"<<exp<<",\"maxAbsA2\":"<<maxA2<<",\"moments\":[";for(int j=0;j<6;j++){if(j)o<<",";o<<"\""<<total[j]<<"\"";}o<<"]}\n";
 assert(total[2]==total[5]&&sums[6][0]==0&&sums[6][1]==0&&sums[6][2]==0&&sums[6][3]==0&&sums[6][4]>0);
 cerr<<"full M6 complete rows "<<cnt<<" expanded "<<exp<<"\n";
}
int main(int argc,char**argv){
 assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=6;j++)fac[j]=fac[j-1]*j;
 if(string(argv[1])=="preflight")preflight();else if(string(argv[1])=="exact")exact();else return 2;
}
