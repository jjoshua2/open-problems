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
U transform(U t,const Perm& p){U u=0;for(int j=0;j<8;j++)u|=((t>>(4*j))&15u)<<(4*p.p[j]);return u;}
U canon(int m,U t){U u=UINT32_MAX;for(auto &p:sym[m].perms)u=min(u,transform(t,p));return u;}
K key(int m,U t){return ((K)sym[m].rep<<32)|canon(m,t);}
int pop(int m){return __builtin_popcount((unsigned)m);}
void init(){
 vector<Perm> ps;for(int s:{1,-1})for(int a=0;a<8;a++){Perm p;for(int i=0;i<8;i++)p.p[i]=(a+s*i+8)%8;ps.push_back(p);}
 for(int m=0;m<256;m++)if(pop(m)==4){
  vector<int> ms;int rep=256;for(auto&p:ps){int mm=0;for(int j=0;j<8;j++)if(m&(1<<j))mm|=1<<p.p[j];ms.push_back(mm);rep=min(rep,mm);}
  auto &z=sym[m];z.rep=rep;for(int j=0;j<16;j++)if(ms[j]==rep)z.perms.push_back(ps[j]);sort(ms.begin(),ms.end());z.sz=unique(ms.begin(),ms.end())-ms.begin();if(rep==m)reps.push_back(m);
  for(int j=0;j<8;j++){int h=(j+1)%8;for(auto [a,b]:{pair(j,h),pair(h,j)})if((m&(1<<a))&&!(m&(1<<b))){int tmp=m^(1<<a),sg=(j==7?-1:1)*((pop(m&((1<<a)-1))+pop(tmp&((1<<b)-1)))%2?-1:1);assert(sg==1);z.hop.push_back(tmp|(1<<b));}}
 }
}
struct Row{U t;uint8_t m,r,w;};
uint64_t fac[16];
uint64_t tf(U t){uint64_t a=1;for(int h=0;h<8;h++)a*=fac[(t>>(4*h))&15];return a;}
template<class F> void en(int M,F func){
 auto rec=[&](auto self,int pos,int n,U t,int r)->void{
  if(pos==7){t|=(U)n<<28;for(int m:reps){if(canon(m,t)!=t)continue;U seen[16];int len=0;for(auto&p:sym[m].perms){U a=transform(t,p);if(find(seen,seen+len,a)==seen+len)seen[len++]=a;}int w=len*sym[m].sz;func(Row{t,(uint8_t)m,(uint8_t)r,(uint8_t)w});}return;}
  for(int j=0;j<=n;j++)self(self,pos+1,n-j,t|((U)j<<(4*pos)),r);
 };
 for(int r=0;r<=M;r++)rec(rec,0,r,0,r);
}
struct Basis{int M;vector<Row> rows;unordered_map<K,U> idx;uint64_t expanded=0;
 Basis(int m):M(m){if(m>=14){rows.reserve(2000000);idx.reserve(2000000);}en(m,[&](Row r){U i=rows.size();rows.push_back(r);assert(idx.emplace(((K)r.m<<32)|r.t,i).second);expanded+=r.w;});uint64_t expected=70;for(int j=1;j<=8;j++)expected=expected*(m+j)/j; // avoid intermediate division truncation when initial70 factor; binomial recurrence exact
 assert(expanded==expected);cerr<<"basis "<<m<<" rows "<<rows.size()<<" expanded "<<expanded<<"\n";}
 U get(int m,U t)const{return idx.at(key(m,t));}
};
vector<I> readq(string path){ifstream in(path);if(!in)throw runtime_error("read "+path);vector<I> q;char c;while(in.get(c))if(c=='"'){string s;getline(in,s,'"');q.push_back(stoll(s));}return q;}
void writeq(string path,const vector<I>& q){ofstream o(path);o<<"[";for(size_t i=0;i<q.size();i++){if(i)o<<",";o<<"\""<<q[i]<<"\"";}o<<"]";}
struct Matrix{vector<U> off,nb;vector<double> val,diag;size_t N;
 Matrix(const Basis& b):N(b.rows.size()){off.reserve(N+1);nb.reserve(N*20);val.reserve(N*20);diag.reserve(N);
 for(auto&r:b.rows){off.push_back(nb.size());diag.push_back(4.*r.r-18.);
  auto put=[&](int m,U t,double a){auto j=b.get(m,t);nb.push_back(j);val.push_back(a*sqrt(double(r.w)/b.rows[j].w));};
  for(int j:sym[r.m].hop)put(j,r.t,-4.);
  for(int h=0;h<8;h++){int n=(r.t>>(4*h))&15,s=(r.m&(1<<h))?3:-3;U d=1u<<(4*h);if(n)put(r.m,r.t-d,-s*sqrt(double(n)));if(r.r<b.M)put(r.m,r.t+d,-s*sqrt(double(n+1)));}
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
 Basis b(14),old(11),old10(10);
 string parent=getenv("AP8_PARENT_DIR")?getenv("AP8_PARENT_DIR"):"/tmp/ap8_refinement";
 auto q=readq(parent+"/bank10.json"),aq=readq(parent+"/bank11.json");
 assert(q.size()==old10.rows.size()&&aq.size()==old.rows.size());vector<double> warm(b.rows.size(),0.);
 for(size_t j=0;j<old.rows.size();j++){auto r=old.rows[j];I x=(r.r<=10?33152*q[old10.get(r.m,r.t)]:0)-704*aq[j];warm[b.get(r.m,r.t)]=double(x)*sqrt(double(r.w)/tf(r.t));}
 scale(warm,1/sqrt(dot(warm,warm)));
 Matrix A(b);const int steps=120;size_t n=warm.size();
 vector<double> prev(n),v=warm,w(n),alpha(steps),beta(steps);
 for(int j=0;j<steps;j++){A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);alpha[j]=dot(v,w);axpy(w,v,-alpha[j]);beta[j]=sqrt(dot(w,w));assert(beta[j]>1e-12&&isfinite(beta[j]));scale(w,1/beta[j]);prev.swap(v);v.swap(w);if((j+1)%20==0)cerr<<"Lanczos step "<<j+1<<"\n";}
 ofstream tr("tridiagonal.txt");tr<<setprecision(17);for(int j=0;j<steps;j++)tr<<alpha[j]<<" "<<beta[j]<<"\n";tr.close();
 assert(system("OPENBLAS_NUM_THREADS=1 python3 diagonalize.py")==0);
 vector<double> coeff(steps);ifstream ci("coefficients.txt");for(double &c:coeff)assert(ci>>c);
 fill(prev.begin(),prev.end(),0.);v=warm;vector<double> out(n,0.);
 for(int j=0;j<steps;j++){axpy(out,v,coeff[j]);if(j+1==steps)break;A.apply(v,w);if(j)axpy(w,prev,-beta[j-1]);axpy(w,v,-alpha[j]);scale(w,1/beta[j]);prev.swap(v);v.swap(w);}
 double mx=0;for(size_t i=0;i<n;i++){auto r=b.rows[i];out[i]*=sqrt(double(tf(r.t))/r.w);mx=max(mx,abs(out[i]));}
 vector<I> result(n);for(size_t i=0;i<n;i++)result[i]=llround(out[i]/mx*1e12);writeq("q14.json",result);
 cerr<<"frozen trial ready, "<<n<<" rows\n";
}
void exact(){
 Basis b(14);auto q=readq("q14.json");assert(q.size()==b.rows.size());
 array<cpp_int,16> norm{},H{},S{};array<uint64_t,16> cnt{},exp{};
 en(15,[&](Row r){int k=r.r;I x=k<=14?q[b.get(r.m,r.t)]:0,v=(4*k-18)*x;
  if(k<=14)for(int j:sym[r.m].hop)v-=4*q[b.get(j,r.t)];
  for(int h=0;h<8;h++){int n=(r.t>>(4*h))&15,s=(r.m&(1<<h))?3:-3;U d=1u<<(4*h);if(n)v-=I(s)*n*q[b.get(r.m,r.t-d)];if(k<14)v-=I(s)*q[b.get(r.m,r.t+d)];}
  assert(abs(v)<(1LL<<52)&&abs(x)<=1000000000000LL);
  uint64_t f=tf(r.t);assert(fac[15]%f==0);uint64_t weight=r.w*(fac[15]/f);
  norm[k]+=cpp_int(weight)*x*x;H[k]+=cpp_int(weight)*x*v;S[k]+=cpp_int(weight)*v*v;cnt[k]++;exp[k]+=r.w;
 });
 ofstream o("moments.json");o<<"{\"ranks\":[";cpp_int N=0,M=0,V=0;uint64_t total=0;for(int k=0;k<16;k++){if(k)o<<",";o<<"{\"rank\":"<<k<<",\"rows\":"<<cnt[k]<<",\"expanded\":"<<exp[k]<<",\"norm\":\""<<norm[k]<<"\",\"fourH\":\""<<H[k]<<"\",\"sixteenH2\":\""<<S[k]<<"\"}";N+=norm[k];M+=H[k];V+=S[k];total+=exp[k];}
 o<<"],\"N\":\""<<N<<"\",\"M\":\""<<M<<"\",\"S\":\""<<V<<"\",\"expanded\":"<<total<<"}\n";
 assert(norm[15]==0&&H[15]==0&&S[15]>0);
 cerr<<"exact M15 complete, expanded "<<total<<"\n";
}
int main(int argc,char**argv){assert(argc==2);omp_set_num_threads(2);init();fac[0]=1;for(int j=1;j<16;j++)fac[j]=fac[j-1]*j;if(string(argv[1])=="propose")propose();else if(string(argv[1])=="exact")exact();else return 2;}
