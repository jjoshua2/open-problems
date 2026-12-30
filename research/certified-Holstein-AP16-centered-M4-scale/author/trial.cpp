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
struct Basis{int M;vector<Row> rows;unordered_map<K,U> idx;uint64_t expanded=0;
 Basis(int m):M(m){if(m==4){rows.reserve(2200000);idx.reserve(2200000);}en(m,[&](Row r){U i=rows.size();rows.push_back(r);assert(idx.emplace(((K)r.m<<48)|r.t,i).second);expanded+=r.w;});uint64_t expected=12870;for(int j=1;j<=16;j++)expected=expected*(m+j)/j; // avoid intermediate division truncation when initial12870 factor; binomial recurrence exact
 assert(expanded==expected);cerr<<"basis "<<m<<" rows "<<rows.size()<<" expanded "<<expanded<<"\n";}
 U get(int m,K t)const{return idx.at(key(m,t));}
};
vector<I> readq(string path){ifstream in(path);if(!in)throw runtime_error("read "+path);vector<I> q;char c;while(in.get(c))if(c=='"'){string s;getline(in,s,'"');q.push_back(stoll(s));}return q;}
void writeq(string path,const vector<I>& q){ofstream o(path);o<<"[";for(size_t i=0;i<q.size();i++){if(i)o<<",";o<<"\""<<q[i]<<"\"";}o<<"]";}
struct Matrix{vector<U> off,nb;vector<double> val,diag;size_t N;
 Matrix(const Basis& b):N(b.rows.size()){off.reserve(N+1);nb.reserve(N*20);val.reserve(N*20);diag.reserve(N);
 for(auto&r:b.rows){off.push_back(nb.size());diag.push_back(4.*r.r-36.);
  auto put=[&](int m,K t,double a){auto j=b.get(m,t);nb.push_back(j);val.push_back(a*sqrt(double(r.w)/b.rows[j].w));};
  for(int j:sym[r.m].hop)put(j,r.t,-4.);
  for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)put(r.m,r.t-d,-s*sqrt(double(n)));if(r.r<b.M)put(r.m,r.t+d,-s*sqrt(double(n+1)));}
 }off.push_back(nb.size());cerr<<"matrix links "<<nb.size()<<"\n";
 }
 void apply(const vector<double>& x,vector<double>& y)const{
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<N;i++){double v=diag[i]*x[i];for(U j=off[i];j<off[i+1];j++)v+=val[j]*x[nb[j]];y[i]=v;}
 }
};
double dot(const vector<double>&a,const vector<double>&b){ // fixed-order partition with 2 threads
 double partial[2]={};
 #pragma omp parallel num_threads(2)
 {int t=omp_get_thread_num();size_t l=a.size()*t/2,u=a.size()*(t+1)/2;double v=0;for(size_t i=l;i<u;i++)v+=a[i]*b[i];partial[t]=v;}
 return partial[0]+partial[1];}
void scale(vector<double>& a,double c){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<a.size();i++)a[i]*=c;}
void axpy(vector<double>&y,const vector<double>&x,double a){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<y.size();i++)y[i]+=a*x[i];}
void propose(){
 Basis b(4);
 vector<double> warm(b.rows.size(),0.);
 for(size_t j=0;j<b.rows.size();j++){auto r=b.rows[j];if(r.r==0)warm[j]=sqrt(double(r.w));}
 scale(warm,1/sqrt(dot(warm,warm)));
 Matrix A(b);const int steps=160;size_t n=warm.size();
 vector<double> prev(n),v=warm,w(n),alpha(steps),beta(steps);
 for(int j=0;j<steps;j++){A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);alpha[j]=dot(v,w);axpy(w,v,-alpha[j]);beta[j]=sqrt(dot(w,w));assert(beta[j]>1e-12&&isfinite(beta[j]));scale(w,1/beta[j]);prev.swap(v);v.swap(w);if((j+1)%20==0)cerr<<"Lanczos step "<<j+1<<"\n";}
 ofstream tr("tridiagonal.txt");tr<<setprecision(17);for(int j=0;j<steps;j++)tr<<alpha[j]<<" "<<beta[j]<<"\n";tr.close();
 assert(system("OPENBLAS_NUM_THREADS=1 python3 diagonalize.py")==0);
 vector<double> coeff(steps);ifstream ci("coefficients.txt");for(double &c:coeff)assert(ci>>c);
 fill(prev.begin(),prev.end(),0.);v=warm;vector<double> out(n,0.);
 for(int j=0;j<steps;j++){axpy(out,v,coeff[j]);if(j+1==steps)break;A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);axpy(w,v,-alpha[j]);scale(w,1/beta[j]);prev.swap(v);v.swap(w);}
 double mx=0;for(size_t i=0;i<n;i++){auto r=b.rows[i];out[i]*=sqrt(double(tf(r.t))/r.w);mx=max(mx,abs(out[i]));}
 vector<I> result(n);for(size_t i=0;i<n;i++)result[i]=llround(out[i]/mx*1e12);writeq("q4.json",result);
 cerr<<"frozen trial ready, "<<n<<" rows\n";
}
void exact(){
 Basis b(4);auto q=readq("q4.json");assert(q.size()==b.rows.size());
 array<cpp_int,6> norm{},H{},S{};array<uint64_t,6> cnt{},exp{};
 en(5,[&](Row r){int k=r.r;I x=k<=4?q[b.get(r.m,r.t)]:0,v=(4*k-36)*x;
  if(k<=4)for(int j:sym[r.m].hop)v-=4*q[b.get(j,r.t)];
  for(int h=0;h<16;h++){int n=(r.t>>(3*h))&7,s=(r.m&(1<<h))?3:-3;K d=1ull<<(3*h);if(n)v-=I(s)*n*q[b.get(r.m,r.t-d)];if(k<4)v-=I(s)*q[b.get(r.m,r.t+d)];}
  assert(abs(v)<(1LL<<52)&&abs(x)<=1000000000000LL);
  cpp_int f=1;for(int h=0;h<16;h++)f*=facG[(r.t>>(3*h))&7];assert(facG[5]%f==0);cpp_int weight=r.w*(facG[5]/f);
  norm[k]+=cpp_int(weight)*x*x;H[k]+=cpp_int(weight)*x*v;S[k]+=cpp_int(weight)*v*v;cnt[k]++;exp[k]+=r.w;
 });
 ofstream o("moments.json");o<<"{\"ranks\":[";cpp_int N=0,M=0,V=0;uint64_t total=0;for(int k=0;k<6;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<cnt[k]<<",\"expanded\":"<<exp[k]<<",\"norm\":\""<<norm[k]<<"\",\"fourH\":\""<<H[k]<<"\",\"sixteenH2\":\""<<S[k]<<"\"}";N+=norm[k];M+=H[k];V+=S[k];total+=exp[k];}
 o<<"],\"N\":\""<<N<<"\",\"M\":\""<<M<<"\",\"S\":\""<<V<<"\",\"expanded\":"<<total<<"}\n";
 assert(norm[5]==0&&H[5]==0&&S[5]>0);
 cerr<<"exact M5 complete, expanded "<<total<<"\n";
}
void preflight(){
 uint64_t n4=0,n5=0,e4=0,e5=0,l4=0;array<uint64_t,6> rows{},expanded{};
 en(5,[&](Row r){n5++;e5+=r.w;rows[r.r]++;expanded[r.r]+=r.w;if(r.r<=4){n4++;e4+=r.w;l4+=sym[r.m].hop.size();for(int h=0;h<16;h++)if((r.t>>(3*h))&7)l4++;if(r.r<4)l4+=16;}});
 uint64_t expected4=12870,expected5=12870;for(int i=1;i<=16;i++){expected4=expected4*(i+4)/i;expected5=expected5*(i+5)/i;}assert(e4==expected4&&e5==expected5);
 // Upper-estimate resident allocations including 2x sparse capacities, generous map estimates, 2x vectors.
 uint64_t mem=2*max(l4,n4*20)*12+2*n4*(16+100+12*8)+128*1024*1024;
 assert(mem<=uint64_t(3.5*1024*1024*1024)&&l4<UINT32_MAX&&n4<UINT32_MAX);
 ofstream o("preflight.json");o<<"{\"M4Rows\":"<<n4<<",\"M4Expanded\":"<<e4<<",\"M4Links\":"<<l4<<",\"M5Rows\":"<<n5<<",\"M5Expanded\":"<<e5<<",\"conservativeBytes\":"<<mem<<",\"ranks\":[";
 for(int k=0;k<=5;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<rows[k]<<",\"expanded\":"<<expanded[k]<<"}";}o<<"]}\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<=5;j++)fac[j]=fac[j-1]*j;facG[0]=1;for(int j=1;j<=5;j++)facG[j]=facG[j-1]*j;if(string(argv[1])=="preflight")preflight();else if(string(argv[1])=="propose")propose();else if(string(argv[1])=="exact")exact();else return 2;}
