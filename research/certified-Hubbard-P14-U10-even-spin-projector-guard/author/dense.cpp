#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=__int128_t;using UI=__uint128_t;using Z=mpz_class;
constexpr int n=1001;
Z cv(UI n){Z z;uint64_t w[2]={uint64_t(n),uint64_t(n>>64)};mpz_import(z.get_mpz_t(),2,-1,sizeof(uint64_t),0,0,w);return z;}
I ci(const Z& x){assert(mpz_sizeinbase(x.get_mpz_t(),2)<=126);Z z=abs(x);uint64_t w[2]={0,0};size_t c;mpz_export(w,&c,-1,sizeof(uint64_t),0,0,z.get_mpz_t());UI a=UI(w[0])|(UI(w[1])<<64);return x<0?-I(a):I(a);}
string st(I x){if(x>=0)return cv(UI(x)).get_str();Z z=-cv(UI(-x));return z.get_str();}
I ab(I x){return x<0?-x:x;}
int main(){
 vector<I> J(n*n),C(n*n),rad(n);vector<int64_t> f(n*n);
 ifstream in("overlap-J.tsv");ifstream zf("dense-Z.i64",ios::binary);assert(in&&zf);
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){int a,b;Z w;in>>a>>b>>w;assert(in&&a==i&&b==j);J[i*n+j]=ci(w*(Z(1)<<32));assert(ab(J[i*n+j])<(I(1)<<114));int64_t v;zf.read((char*)&v,8);assert(zf&&abs(v)<(1LL<<52));f[i*n+j]=v;}
 int k;char ch;assert(!(in>>k)&&!zf.get(ch));long long ops=0;
 for(int k=0;k<n;k++)for(int i=k;i<n;i++){I a=f[i*n+k];for(int j=k;j<=i;j++){C[i*n+j]+=a*I(f[j*n+k]);ops++;}}
 assert(ops<=170000000);
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){assert(ab(C[i*n+j])<(I(1)<<114));I v=ab(J[i*n+j]-C[i*n+j]);rad[i]+=v;rad[j]+=v;}
 ofstream out("dense-residual.tsv");I minm=0;bool pass=true;
 for(int i=0;i<n;i++){assert(ab(C[i*n+i])<(I(1)<<114)&&rad[i]<(I(1)<<125));I d=J[i*n+i]-C[i*n+i],m=d-rad[i];assert(ab(m)<(I(1)<<126));out<<i<<'\t'<<st(d)<<'\t'<<st(rad[i])<<'\t'<<st(m)<<'\n';if(!i||m<minm)minm=m;pass&=m>0;}
 ofstream rr("dense-result.txt");rr<<ops<<'\t'<<st(minm)<<'\t'<<pass<<'\n';return pass?0:9;
}
