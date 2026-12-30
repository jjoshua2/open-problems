#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
using I=long long;using U=uint64_t;using X=mpz_class;using W=__uint128_t;using T=array<int,8>;
struct Acc{
uint64_t d[3]{};
void add(W v,uint64_t w){
 W l=(W)(uint64_t)v*w,h=(v>>64)*w+(l>>64);
 W a=(W)d[0]+(uint64_t)l,b=(W)d[1]+(uint64_t)h+(a>>64),c=(W)d[2]+(h>>64)+(b>>64);
 assert((c>>64)==0);d[0]=a;d[1]=b;d[2]=c;
}
X value(){X a;mpz_import(a.get_mpz_t(),3,-1,8,0,0,d);return a;}
};
vector<T> ns;vector<int> rs;vector<I> weights;unordered_map<U,int> lookup; U p[8];I fac[21];
U key(const T& t){U k=0;for(int i=0;i<8;i++)k+=p[i]*t[i];return k;}
void tuples(T& t,int i,int left,int r){if(i==7){t[i]=left;lookup[key(t)]=ns.size();ns.push_back(t);rs.push_back(r);I w=fac[20];for(int x:t)w/=fac[x];weights.push_back(w);return;}for(t[i]=0;t[i]<=left;t[i]++)tuples(t,i+1,left-t[i],r);}
int main(){
for(int i=0;i<8;i++)p[i]=(i?23*p[i-1]:1);fac[0]=1;for(int i=1;i<21;i++)fac[i]=fac[i-1]*i;
T t{};lookup.reserve(3200000);for(int r=0;r<=20;r++)tuples(t,0,r,r);int n=ns.size();assert(n==3108105);
vector<int> masks,canon;int mi[256];for(int m=0;m<256;m++)if(__builtin_popcount((unsigned)m)==4)mi[m]=masks.size(),masks.push_back(m);
vector<T> perms;for(int s:{-1,1})for(int r=0;r<8;r++){T g;for(int i=0;i<8;i++)g[i]=(r+s*i+8)%8;perms.push_back(g);}
vector<array<int,16>> pm(70);for(int a=0;a<70;a++){for(int j=0;j<16;j++){int m=0;for(int i=0;i<8;i++)m|=((masks[a]>>i)&1)<<perms[j][i];pm[a][j]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}
assert(canon.size()==8);
int n18=upper_bound(rs.begin(),rs.end(),18)-rs.begin(),n19=upper_bound(rs.begin(),rs.end(),19)-rs.begin();assert(n18*70==109359250&&n19*70==155405250);vector<I> q(70ull*n18,LLONG_MIN),aq(70ull*n19);
ifstream in("/tmp/ap8_m18/q18.json");string s;char c;size_t nr=0,assigned=0;I peak=0;
array<size_t,21> count{};
for(int j=0;j<n && rs[j]<=18;j++){U k=key(ns[j]);array<U,16> keys{};for(int g=0;g<16;g++)for(int i=0;i<8;i++)keys[g]+=p[perms[g][i]]*ns[j][i];
for(int a:canon){bool minimal=true;for(int g=0;g<16;g++)if(pm[a][g]==a&&keys[g]<k)minimal=false;if(!minimal)continue;
while(in.get(c)&&c!='"'){}assert(in&&c=='"');getline(in,s,'"');I v=stoll(s);peak=max(peak,abs(v));nr++;count[rs[j]]++;
for(int g=0;g<16;g++){size_t l=(size_t)pm[a][g]*n18+lookup.at(keys[g]);if(q[l]==LLONG_MIN){q[l]=v;assigned++;}else assert(q[l]==v);}
}}
while(in.get(c))assert(c!='"');
assert(nr==6845092&&assigned==109359250&&peak==1000000000000LL);
for(I x:q)assert(x!=LLONG_MIN);
cout<<"census "<<n<<" representatives "<<nr<<" expanded "<<assigned<<" peak "<<peak<<endl;
vector<array<int,16>> neighbors(n);for(int j=0;j<n;j++){U k=key(ns[j]);for(int i=0;i<8;i++){neighbors[j][i]=ns[j][i]?lookup.at(k-p[i]):-1;neighbors[j][8+i]=rs[j]<20?lookup.at(k+p[i]):-1;}}
vector<vector<int>> hops(70);int totalhop=0;
for(int a=0;a<70;a++){int m=masks[a];for(int i=0;i<8;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+8)%8;if(!(m>>j&1)){int par=abs(i-j)==7;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hops[a].push_back(mi[m^(1<<i)^(1<<j)]);totalhop++;}}}assert(totalhop==320);

// A q scatter, source M18, target complete M19, independent physical rows.
for(int a=0;a<70;a++){int m=masks[a];auto base=(size_t)a*n18, dst=(size_t)a*n19;for(int j=0;j<n18;j++){int r=rs[j];I v=q[base+j];if(!v)continue;aq[dst+j]+=(4*r-18)*v;for(int b:hops[a])aq[(size_t)b*n19+j]-=4*v;for(int i=0;i<8;i++){int s=(m>>i&1)?-3:3;if(neighbors[j][8+i]>=0)aq[dst+neighbors[j][8+i]]+=s*(ns[j][i]+1)*v;if(neighbors[j][i]>=0)aq[dst+neighbors[j][i]]+=s*v;}}}
I maxa=0;for(I x:aq)maxa=max(maxa,abs(x));assert(peak<LLONG_MAX/1000&&maxa<LLONG_MAX/1000);
cout<<"peak Aq "<<maxa<<endl;
array<array<Acc,12>,21> moments{};array<size_t,21> ex{};I peak2=0;
auto getq=[&](int a,int j)->I{return j>=0&&j<n18?q[(size_t)a*n18+j]:0;};
auto geta=[&](int a,int j)->I{return j>=0&&j<n19?aq[(size_t)a*n19+j]:0;};
for(int a=0;a<70;a++){int m=masks[a];for(int j=0;j<n;j++){int r=rs[j];I x=getq(a,j),y=geta(a,j);
I z=(4*r-18)*y;for(int b:hops[a])z-=4*geta(b,j);
for(int i=0;i<8;i++){int s=(m>>i&1)?-3:3;z+=s*(ns[j][i]*geta(a,neighbors[j][i])+geta(a,neighbors[j][8+i]));}
peak2=max(peak2,abs(z));ex[r]++;I w=weights[j];
auto add=[&](int pos,I u,I v){W au=abs(u),av=abs(v);moments[r][2*pos+((u<0)^(v<0))].add(au*av,w);};
add(0,x,x);add(1,x,y);add(2,y,y);add(3,y,z);add(4,z,z);add(5,x,z);
}}
array<X,6> total{};
for(int r=0;r<21;r++){cout<<r<<" "<<ex[r];for(int i=0;i<6;i++){X v=moments[r][2*i].value()-moments[r][2*i+1].value();cout<<" "<<v;total[i]+=v;}cout<<endl;}
cout<<"total";for(auto x:total)cout<<" "<<x;cout<<endl;assert(total[2]==total[5]);cout<<"peak A2q "<<peak2<<endl;
}
