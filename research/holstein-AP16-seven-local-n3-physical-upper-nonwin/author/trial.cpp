#include <bits/stdc++.h>
#include <gmpxx.h>
#include <omp.h>
using namespace std;using U=uint32_t;using K=uint64_t;using I=int64_t;using G=mpz_class;
constexpr int M=14,steps=160; constexpr int w[7]={12,29,38,42,38,29,12},t[6]={10,33,57,57,33,10};
constexpr K mask28=(1ull<<28)-1; uint64_t fac[15]; vector<int> masks;
K ref(K k){K z=0;for(int j=0;j<7;j++){z|=((k>>(4*j))&15ull)<<(4*(6-j));z|=((k>>(28+j))&1ull)<<(28+6-j);}return z;}
K canon(K k){return min(k,ref(k));}
int rankof(K k){int r=0;for(int j=0;j<7;j++)r+=(k>>(4*j))&15;return r;}
uint64_t fact(K k){uint64_t f=1;for(int j=0;j<7;j++)f*=fac[(k>>(4*j))&15];return f;}
int orbit(K k){return ref(k)==k?1:2;}
int diag(K k){int a=450;for(int j=0;j<7;j++)a+=4*w[j]*((k>>(4*j))&15);return a;}
template<class F>void edges(K k,F f){int m=k>>28,r=rankof(k);for(int j=0;j<6;j++)if(((m>>j)^(m>>(j+1)))&1)f(canon(k^((3ull<<j)<<28)), -4*t[j],1.0);
for(int j=0;j<7;j++){int n=(k>>(4*j))&15,s=-3*w[j]*((m>>j&1)?1:-1);K d=1ull<<(4*j);if(n)f(canon(k-d),s*n,sqrt(double(n)));if(r<M)f(canon(k+d),s,sqrt(double(n+1)));}}
struct Basis{vector<K> keys;unordered_map<K,U> idx;uint64_t exp=0,links=0;Basis(){keys.reserve(2100000);for(int m:masks){auto rec=[&](auto self,int pos,int left,K k)->void{if(pos==6){k|=K(left)<<24;if(canon(k)==k){keys.push_back(k);exp+=orbit(k);}return;}for(int n=0;n<=left;n++)self(self,pos+1,left-n,k|(K(n)<<(4*pos)));};for(int r=0;r<=M;r++)rec(rec,0,r,K(m)<<28);}sort(keys.begin(),keys.end());assert(exp==4069800);assert(adjacent_find(keys.begin(),keys.end())==keys.end());for(K k:keys)edges(k,[&](K,int,double){links++;});
uint64_t mem=keys.capacity()*8+keys.size()*96+links*12+(keys.size()+1)*4+keys.size()*8*12+128ull*1024*1024;assert(keys.size()<=2100000&&links<UINT32_MAX&&mem<=2ull*1024*1024*1024);
cerr<<"PREFLIGHT rows "<<keys.size()<<" expanded "<<exp<<" directed "<<links<<" conservative_bytes "<<mem<<"\n";idx.reserve(keys.size());for(U i=0;i<keys.size();i++)assert(idx.emplace(keys[i],i).second);}
U get(K k)const{return idx.at(k);}};
struct Matrix{vector<U> off,nb;vector<double> val,d;Matrix(Basis&b){off.reserve(b.keys.size()+1);nb.reserve(b.links);val.reserve(b.links);d.reserve(b.keys.size());for(auto k:b.keys){off.push_back(nb.size());d.push_back(diag(k));edges(k,[&](K y,int a,double sq){int h=rankof(y)-rankof(k);double coeff=(h<0?a/sq:a*sq);nb.push_back(b.get(y));val.push_back(coeff*sqrt(double(orbit(k))/orbit(y)));});}off.push_back(nb.size());assert(nb.size()==b.links);}
void apply(const vector<double>&x,vector<double>&y){size_t N=d.size();
#pragma omp parallel for schedule(static)
for(size_t i=0;i<N;i++){double s=d[i]*x[i];for(U j=off[i];j<off[i+1];j++)s+=val[j]*x[nb[j]];y[i]=s;}}};
double dot(const vector<double>&a,const vector<double>&b){double p[2]={};
#pragma omp parallel num_threads(2)
{int id=omp_get_thread_num();for(size_t i=a.size()*id/2;i<a.size()*(id+1)/2;i++)p[id]+=a[i]*b[i];}return p[0]+p[1];}
void scale(vector<double>&a,double c){
#pragma omp parallel for schedule(static)
for(size_t i=0;i<a.size();i++)a[i]*=c;}
void axpy(vector<double>&y,const vector<double>&x,double a){
#pragma omp parallel for schedule(static)
for(size_t i=0;i<y.size();i++)y[i]+=a*x[i];}
void propose(Basis&b){size_t n=b.keys.size();Matrix A(b);vector<double> warm(n),prev(n),v(n),ww(n),alpha(steps),beta(steps);for(size_t i=0;i<n;i++)if(rankof(b.keys[i])==0)warm[i]=sqrt(double(orbit(b.keys[i])));scale(warm,1/sqrt(dot(warm,warm)));v=warm;
for(int j=0;j<steps;j++){A.apply(v,ww);if(j)axpy(ww,prev,-beta[j-1]);alpha[j]=dot(v,ww);axpy(ww,v,-alpha[j]);beta[j]=sqrt(dot(ww,ww));assert(beta[j]>1e-12&&isfinite(beta[j])&&isfinite(alpha[j]));scale(ww,1/beta[j]);prev.swap(v);v.swap(ww);if((j+1)%20==0)cerr<<"Lanczos "<<j+1<<"\n";}
ofstream tr("tridiagonal.txt");tr<<setprecision(17);for(int j=0;j<steps;j++)tr<<alpha[j]<<" "<<beta[j]<<"\n";tr.close();assert(system("OPENBLAS_NUM_THREADS=1 python3 diagonalize.py")==0);vector<double> c(steps),out(n);ifstream cf("coefficients.txt");for(auto &a:c)assert(cf>>a);fill(prev.begin(),prev.end(),0.);v=warm;
for(int j=0;j<steps;j++){axpy(out,v,c[j]);if(j+1==steps)break;A.apply(v,ww);if(j)axpy(ww,prev,-beta[j-1]);axpy(ww,v,-alpha[j]);scale(ww,1/beta[j]);prev.swap(v);v.swap(ww);}
double mx=0;for(size_t i=0;i<n;i++){K k=b.keys[i];out[i]*=sqrt(double(fact(k))/orbit(k));assert(isfinite(out[i]));mx=max(mx,abs(out[i]));}assert(mx>0);ofstream q("q.tsv");for(size_t i=0;i<n;i++)q<<b.keys[i]<<" "<<llround(out[i]/mx*1e12)<<"\n";
}
void exact(Basis&b){vector<I>q(b.keys.size());ifstream in("q.tsv");for(size_t i=0;i<q.size();i++){K k;assert(in>>k>>q[i]);assert(k==b.keys[i]&&abs(q[i])<=1000000000000LL);}K a;assert(!(in>>a));G N=0,P=0;array<G,15>nr{},mr{};array<uint64_t,15> cnt{},exp{};
for(size_t i=0;i<q.size();i++){K k=b.keys[i];I x=q[i],v=I(diag(k))*x;edges(k,[&](K y,int z,double){v+=I(z)*q[b.get(y)];});assert(abs(v)<=10000000000000000LL);uint64_t f=fact(k);assert(fac[14]%f==0);G weight=orbit(k)*(fac[14]/f);int r=rankof(k);nr[r]+=weight*x*x;mr[r]+=weight*x*v;cnt[r]++;exp[r]+=orbit(k);}
ofstream o("moments.json");o<<"{\"ranks\":[";for(int r=0;r<=14;r++){if(r)o<<",";N+=nr[r];P+=mr[r];o<<"{\"r\":"<<r<<",\"rows\":"<<cnt[r]<<",\"expanded\":"<<exp[r]<<",\"norm\":\""<<nr[r]<<"\",\"mean_A\":\""<<mr[r]<<"\"}";}assert(N>0);o<<"],\"N\":\""<<N<<"\",\"M\":\""<<P<<"\"}\n";}
int main(int argc,char**argv){assert(argc==2);omp_set_dynamic(0);omp_set_num_threads(2);fac[0]=1;for(int j=1;j<=14;j++)fac[j]=fac[j-1]*j;for(int m=0;m<128;m++)if(__builtin_popcount((unsigned)m)==3)masks.push_back(m);assert(masks.size()==35);Basis b;if(string(argv[1])=="propose")propose(b);else if(string(argv[1])=="exact")exact(b);else return 2;}
