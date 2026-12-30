#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using W=__uint128_t;using T=array<int,16>;
vector<T> ns;vector<int> ranks;vector<I> weights;unordered_map<U,int> lookup;U p[16];I fac[8];
U key(T const& t){U x=0;for(int i=0;i<16;i++)x+=p[i]*t[i];return x;}
void tuples(T& t,int i,int left,int r){if(i==15){t[i]=left;lookup[key(t)]=ns.size();ns.push_back(t);ranks.push_back(r);I w=fac[7];for(int x:t){assert(w%fac[x]==0);w/=fac[x];}weights.push_back(w);return;}for(t[i]=0;t[i]<=left;t[i]++)tuples(t,i+1,left-t[i],r);}
string fmt(X x){if(x<0)return "-"+fmt(-x);if(!x)return "0";string s;while(x){s.push_back('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
int main(){
for(int i=0;i<16;i++)p[i]=i?9*p[i-1]:1;fac[0]=1;for(int i=1;i<8;i++)fac[i]=fac[i-1]*i;
T t{};for(int r=0;r<=7;r++)tuples(t,0,r,r);int n=ns.size(),n6=upper_bound(ranks.begin(),ranks.end(),6)-ranks.begin(),n5=upper_bound(ranks.begin(),ranks.end(),5)-ranks.begin(),n4=upper_bound(ranks.begin(),ranks.end(),4)-ranks.begin();assert(n==245157&&n6==74613&&n5==20349&&n4==4845);
vector<int> masks,canon;array<int,65536> mi{};for(int m=0;m<65536;m++)if(__builtin_popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
vector<T> perms;for(int s:{-1,1})for(int r=0;r<16;r++){T q;for(int i=0;i<16;i++)q[i]=(r+s*i+16)%16;perms.push_back(q);}
vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==440);
size_t N5=(size_t)n5*masks.size();vector<I> q(N5,LLONG_MIN);
ifstream in("/tmp/ap16_center_m5/q5.json");char c;string s;size_t nr=0,assigned=0;I peak=0;
for(int j=0;j<n5;j++){U k=key(ns[j]);array<U,32> keys{};array<int,32> row{};for(int g=0;g<32;g++){for(int i=0;i<16;i++)keys[g]+=p[perms[g][i]]*ns[j][i];row[g]=lookup.at(keys[g]);}
for(int a:canon){bool minimal=true;for(int g=0;g<32;g++)if(pm[a][g]==a&&keys[g]<k)minimal=false;if(!minimal)continue;
while(in.get(c)&&c!='"'){}assert(in&&c=='"');getline(in,s,'"');I v=stoll(s);peak=max(peak,abs(v));nr++;
for(int g=0;g<32;g++){size_t k=(size_t)pm[a][g]*n5+row[g];if(q[k]==LLONG_MIN){q[k]=v;assigned++;}else assert(q[k]==v);}
}}
while(in.get(c))assert(c!='"');assert(nr==8188064&&assigned==N5&&N5==261891630);for(I x:q)assert(x!=LLONG_MIN);
assert(peak>0&&peak<=1000000000000LL);cout<<"census "<<n<<" reps "<<nr<<" expanded "<<assigned<<" peak "<<peak<<endl;


vector<array<int,16>> up(n6),dn(n);vector<vector<pair<int,int>>> downs(n);
vector<U> tk(n);for(int j=0;j<n;j++){U k=tk[j]=key(ns[j]);for(int i=0;i<16;i++){dn[j][i]=ns[j][i]?lookup.at(k-p[i]):-1;if(ns[j][i])downs[j].emplace_back(i,dn[j][i]);if(j<n6)up[j][i]=ranks[j]<6?lookup.at(k+p[i]):-1;}}
vector<vector<int>> hops(masks.size());size_t nh=0;
for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int par=abs(i-j)==15;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hops[a].push_back(mi[m^(1<<i)^(1<<j)]);nh++;}}}assert(nh==109824);cout<<"signed hops "<<nh<<endl;
vector<vector<int>> stabs;vector<int> cind(masks.size(),-1);for(size_t ii=0;ii<canon.size();ii++){int a=canon[ii];cind[a]=ii;vector<int>s;for(int g=0;g<32;g++)if(pm[a][g]==a)s.push_back(g);stabs.push_back(s);}
vector<vector<int>> torep(masks.size());vector<int> rindex(masks.size());
for(int a=0;a<(int)masks.size();a++){int m=*min_element(pm[a].begin(),pm[a].end());rindex[a]=cind[m];assert(rindex[a]>=0);for(int g=0;g<32;g++)if(pm[a][g]==m)torep[a].push_back(g);}
vector<array<int,32>> tr(n6);
for(int j=0;j<n6;j++)for(int g=0;g<32;g++){U v=0;for(int i=0;i<16;i++)v+=p[perms[g][i]]*ns[j][i];tr[j][g]=lookup.at(v);}
// literal q5; independently gather A q on M6 invariant representative chart,
// dense tuple x canonical electronic-mask table (not author's serialized bank).
size_t C=canon.size();vector<I> aq((size_t)n6*C,LLONG_MIN);
auto qget=[&](int a,int j)->I{return j>=0&&j<n5?q[(size_t)a*n5+j]:0;};
I maxa=0;size_t nfound=0;
for(int j=0;j<n6;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){bool keep=true;for(int g:stabs[ii])if(tk[tr[j][g]]<tk[j]){keep=false;break;}if(!keep)continue;
int a=canon[ii],m=masks[a];I x=qget(a,j),v=(4*r-36)*x;
if(r<=5){for(int b:hops[a])v-=4*qget(b,j);if(r<5)for(int i=0;i<16;i++){int s=(m>>i&1)?-3:3;v+=s*qget(a,up[j][i]);}}
for(auto [i,d]:downs[j]){int s=(m>>i&1)?-3:3;v+=s*ns[j][i]*qget(a,d);}
aq[(size_t)j*C+ii]=v;maxa=max(maxa,abs(v));nfound++;
}}assert(nfound==30018404);assert(maxa<LLONG_MAX/1000&&peak<LLONG_MAX/1000);cout<<"Aq reps "<<nfound<<" peak "<<maxa<<endl;
// Independent fixed positive Jacobi rank factors from prelock.
array<int,7> wf;for(int r=0;r<=6;r++){int d=54+4*r;wf[r]=(2*64*54+d)/(2*d);}
assert((wf==array<int,7>{64,60,56,52,49,47,44}));
vector<I> B(aq.size(),LLONG_MIN);
I maxb=0;
for(int j=0;j<n6;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){
I y=aq[(size_t)j*C+ii];if(y==LLONG_MIN)continue;
I x=qget(canon[ii],j),b=wf[r]*(y+90*x);B[(size_t)j*C+ii]=b;maxb=max(maxb,abs(b));
}}
assert(maxb<LLONG_MAX/1000);cout<<"peak B "<<maxb<<endl;
// Exact compact lookup: min canonical tuple by independent precomputed transform table.
auto get=[&](int a,int j)->I{if(j<0||j>=n6)return 0;int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}I x=B[(size_t)best*C+rindex[a]];assert(x!=LLONG_MIN);return x;};
struct Acc{uint64_t d[3]{};void add(W v,uint64_t w){W l=(W)(uint64_t)v*w,h=(v>>64)*w+(l>>64);W a=(W)d[0]+(uint64_t)l,b=(W)d[1]+(uint64_t)h+(a>>64),c=(W)d[2]+(h>>64)+(b>>64);assert((c>>64)==0);d[0]=a;d[1]=b;d[2]=c;}mpz_class value(){mpz_class a;mpz_import(a.get_mpz_t(),3,-1,8,0,0,d);return a;}};
array<array<Acc,20>,8> moments{};array<size_t,8> count{},orbits{};I max2=0;
for(int j=0;j<n;j++){U key0=tk[j];array<U,32> ks{};for(int g=0;g<32;g++)for(int i=0;i<16;i++)ks[g]+=p[perms[g][i]]*ns[j][i];
int r=ranks[j];for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){if(ks[g]<key0){keep=false;break;}eq+=(ks[g]==key0);}if(!keep)continue;assert(eq>0&&32%eq==0);int w=32/eq;orbits[r]++;count[r]+=w;
int a=canon[ii],m=masks[a];I x=qget(a,j),y=r<=6?aq[(size_t)j*C+ii]:0,b=r<=6?B[(size_t)j*C+ii]:0,z=(4*r-36)*b;assert(y!=LLONG_MIN&&b!=LLONG_MIN);
if(r<=6){for(int b:hops[a])z-=4*get(b,j);if(r<6)for(int i=0;i<16;i++){int s=(m>>i&1)?-3:3;z+=s*get(a,up[j][i]);}}
for(auto [i,d]:downs[j]){int s=(m>>i&1)?-3:3;z+=s*ns[j][i]*get(a,d);}
max2=max(max2,abs(z));I Wgt=w*weights[j];auto add=[&](int pos,I u,I v){W au=abs(u),av=abs(v);moments[r][2*pos+((u<0)^(v<0))].add(au*av,Wgt);};
add(0,x,x);add(1,x,b);add(2,b,b);add(3,x,y);add(4,x,z);add(5,b,z);add(6,y,y);add(7,y,z);add(8,z,z);add(9,b,y);
}}
array<mpz_class,10> total{};for(int r=0;r<8;r++){cout<<r<<" "<<count[r]<<" "<<orbits[r];for(int k=0;k<10;k++){mpz_class v=moments[r][2*k].value()-moments[r][2*k+1].value();cout<<" "<<v;total[k]+=v;}cout<<endl;}cout<<"total";for(auto x:total)cout<<" "<<x;cout<<endl;assert(total[4]==total[9]);cout<<"peak AB "<<max2<<endl;
}
