#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
using I=long long;using U=uint64_t;using X=mpz_class;using W=__uint128_t;using T=array<int,6>;
vector<T> ns;vector<int> rs;vector<X> weights;unordered_map<U,int> lookup; U p[6];X fac[22];
U key(const T& t){U k=0;for(int i=0;i<6;i++)k+=p[i]*t[i];return k;}
void tuples(T& t,int i,int left,int r){if(i==5){t[i]=left;lookup[key(t)]=ns.size();ns.push_back(t);rs.push_back(r);X w=fac[21];for(int x:t){assert(mpz_divisible_p(w.get_mpz_t(),fac[x].get_mpz_t()));w/=fac[x];};weights.push_back(w);return;}for(t[i]=0;t[i]<=left;t[i]++)tuples(t,i+1,left-t[i],r);}
int main(){
for(int i=0;i<6;i++)p[i]=(i?23*p[i-1]:1);fac[0]=1;for(int i=1;i<22;i++)fac[i]=fac[i-1]*i;
T t{};lookup.reserve(320000);for(int r=0;r<=21;r++)tuples(t,0,r,r);int n=ns.size();assert(n==296010);
vector<int> masks,canon;int mi[64];for(int m=0;m<64;m++)if(__builtin_popcount((unsigned)m)==3)mi[m]=masks.size(),masks.push_back(m);
vector<T> perms;for(int s:{-1,1})for(int r=0;r<6;r++){T g;for(int i=0;i<6;i++)g[i]=(r+s*i+6)%6;perms.push_back(g);}
vector<array<int,12>> pm(20);for(int a=0;a<20;a++){for(int j=0;j<12;j++){int m=0;for(int i=0;i<6;i++)m|=((masks[a]>>i)&1)<<perms[j][i];pm[a][j]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}
assert(canon.size()==3);
vector<I> q(20ull*n,LLONG_MIN),aq(20ull*n);
ifstream in("/tmp/p6_fp32_m20/q20.json");string s;char c;size_t nr=0,assigned=0;I peak=0;
array<size_t,22> count{};
for(int j=0;j<n && rs[j]<=20;j++){U k=key(ns[j]);array<U,12> keys{};for(int g=0;g<12;g++)for(int i=0;i<6;i++)keys[g]+=p[perms[g][i]]*ns[j][i];
for(int a:canon){bool minimal=true;for(int g=0;g<12;g++)if(pm[a][g]==a&&keys[g]<k)minimal=false;if(!minimal)continue;
while(in.get(c)&&c!='"'){}assert(in&&c=='"');getline(in,s,'"');I v=stoll(s);peak=max(peak,abs(v));nr++;count[rs[j]]++;
for(int g=0;g<12;g++){size_t l=(size_t)pm[a][g]*n+lookup.at(keys[g]);if(q[l]==LLONG_MIN){q[l]=v;assigned++;}else assert(q[l]==v);}
}}
while(in.get(c))assert(c!='"');
assert(nr==386872&&assigned==4604600&&peak==1000000000000LL);
for(int a=0;a<20;a++)for(int j=0;j<n;j++){auto &x=q[(size_t)a*n+j];if(rs[j]<=20)assert(x!=LLONG_MIN);else{assert(x==LLONG_MIN);x=0;}}
cout<<"census "<<n<<" representatives "<<nr<<" expanded "<<assigned<<" peak "<<peak<<endl;
vector<array<int,12>> neighbors(n);for(int j=0;j<n;j++){U k=key(ns[j]);for(int i=0;i<6;i++){neighbors[j][i]=ns[j][i]?lookup.at(k-p[i]):-1;neighbors[j][6+i]=rs[j]<21?lookup.at(k+p[i]):-1;}}
vector<vector<int>> hops(20);int totalhop=0;
for(int a=0;a<20;a++){int m=masks[a];for(int i=0;i<6;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+6)%6;if(!(m>>j&1)){int par=0;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hops[a].push_back(mi[m^(1<<i)^(1<<j)]);totalhop++;}}}assert(totalhop==72);
for(int a=0;a<20;a++){int m=masks[a];auto base=(size_t)a*n;for(int j=0;j<n;j++){int r=rs[j];I v=q[base+j];if(!v)continue;aq[base+j]+=(8*r-27)*v;for(int b:hops[a])aq[(size_t)b*n+j]-=8*v;for(int i=0;i<6;i++){int s=(m>>i&1)?-6:6;if(neighbors[j][6+i]>=0)aq[base+neighbors[j][6+i]]+=s*(ns[j][i]+1)*v;if(neighbors[j][i]>=0)aq[base+neighbors[j][i]]+=s*v;}}}
assert(peak*1000<LLONG_MAX);
array<array<X,3>,22> moments{};array<size_t,22> ex{};I maxa=0;
for(int a=0;a<20;a++)for(int j=0;j<n;j++){auto k=(size_t)a*n+j;int r=rs[j];long x=q[k],y=aq[k];const X &w=weights[j];maxa=max(maxa,abs(aq[k]));ex[r]++;moments[r][0]+=w*x*x;moments[r][1]+=w*x*y;moments[r][2]+=w*y*y;}
array<X,3> total{};
for(int r=0;r<22;r++){cout<<r<<" "<<ex[r];auto &vals=moments[r];for(int i=0;i<3;i++){cout<<" "<<vals[i];total[i]+=vals[i];}cout<<endl;}
cout<<"total";for(auto x:total)cout<<" "<<x;cout<<endl;
cout<<"peak Aq "<<maxa<<endl;
}
