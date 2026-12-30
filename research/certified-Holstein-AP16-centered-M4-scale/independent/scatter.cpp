#include <bits/stdc++.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using T=array<int,16>;
vector<T> ns;vector<int> ranks;vector<I> weights;unordered_map<U,int> lookup;U p[16];I fac[6];
U key(T const& t){U x=0;for(int i=0;i<16;i++)x+=p[i]*t[i];return x;}
void tuples(T& t,int i,int left,int r){if(i==15){t[i]=left;lookup[key(t)]=ns.size();ns.push_back(t);ranks.push_back(r);I w=fac[5];for(int x:t){assert(w%fac[x]==0);w/=fac[x];}weights.push_back(w);return;}for(t[i]=0;t[i]<=left;t[i]++)tuples(t,i+1,left-t[i],r);}
string fmt(X x){if(x<0)return "-"+fmt(-x);if(!x)return "0";string s;while(x){s.push_back('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
int main(){
for(int i=0;i<16;i++)p[i]=i?7*p[i-1]:1;fac[0]=1;for(int i=1;i<6;i++)fac[i]=fac[i-1]*i;
T t{};for(int r=0;r<=5;r++)tuples(t,0,r,r);int n=ns.size(),n4=upper_bound(ranks.begin(),ranks.end(),4)-ranks.begin();assert(n==20349&&n4==4845);
vector<int> masks,canon;array<int,65536> mi{};for(int m=0;m<65536;m++)if(__builtin_popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
vector<T> perms;for(int s:{-1,1})for(int r=0;r<16;r++){T q;for(int i=0;i<16;i++)q[i]=(r+s*i+16)%16;perms.push_back(q);}
vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==440);
size_t N4=(size_t)n4*masks.size();vector<I> q(N4,LLONG_MIN),aq(N4);
ifstream in("/tmp/ap16_center_m4/q4.json");char c;string s;size_t nr=0,assigned=0;I peak=0;
for(int j=0;j<n4;j++){U k=key(ns[j]);array<U,32> keys{};array<int,32> row{};for(int g=0;g<32;g++){for(int i=0;i<16;i++)keys[g]+=p[perms[g][i]]*ns[j][i];row[g]=lookup.at(keys[g]);}
for(int a:canon){bool minimal=true;for(int g=0;g<32;g++)if(pm[a][g]==a&&keys[g]<k)minimal=false;if(!minimal)continue;
while(in.get(c)&&c!='"'){}assert(in&&c=='"');getline(in,s,'"');I v=stoll(s);peak=max(peak,abs(v));nr++;
for(int g=0;g<32;g++){size_t k=(size_t)pm[a][g]*n4+row[g];if(q[k]==LLONG_MIN){q[k]=v;assigned++;}else assert(q[k]==v);}
}}
while(in.get(c))assert(c!='"');assert(nr==1950974&&assigned==N4&&N4==62355150);for(I x:q)assert(x!=LLONG_MIN);
assert(peak>0&&peak<=1000000000000LL);cout<<"census "<<n<<" reps "<<nr<<" expanded "<<assigned<<" peak "<<peak<<endl;
vector<array<int,16>> up(n4),dn(n);vector<vector<pair<int,int>>> downs(n);
for(int j=0;j<n;j++){U k=key(ns[j]);for(int i=0;i<16;i++){dn[j][i]=ns[j][i]?lookup.at(k-p[i]):-1;if(ns[j][i])downs[j].emplace_back(i,dn[j][i]);if(j<n4)up[j][i]=ranks[j]<4?lookup.at(k+p[i]):-1;}}
vector<vector<int>> hops(masks.size());size_t nh=0;
for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int par=abs(i-j)==15;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hops[a].push_back(mi[m^(1<<i)^(1<<j)]);nh++;}}}
cout<<"signed hops "<<nh<<endl;
for(int a=0;a<(int)masks.size();a++){int m=masks[a];size_t base=(size_t)a*n4;for(int j=0;j<n4;j++){I x=q[base+j];if(!x)continue;aq[base+j]+=(4*ranks[j]-36)*x;for(int b:hops[a])aq[(size_t)b*n4+j]-=4*x;for(int i=0;i<16;i++){int s=(m>>i&1)?-3:3;if(up[j][i]>=0)aq[base+up[j][i]]+=s*(ns[j][i]+1)*x;if(dn[j][i]>=0)aq[base+dn[j][i]]+=s*x;}}}
array<array<X,3>,6> moment{};array<size_t,6> count{};I maxa=0;
auto add=[&](X& sum,X w,X x,X y){X t,z;assert(!__builtin_mul_overflow(w,x,&t));assert(!__builtin_mul_overflow(t,y,&z));assert(!__builtin_add_overflow(sum,z,&sum));};
for(int a=0;a<(int)masks.size();a++){int m=masks[a];size_t base=(size_t)a*n4;for(int j=0;j<n;j++){int r=ranks[j];I x=j<n4?q[base+j]:0,y=j<n4?aq[base+j]:0;
if(r==5){for(auto [i,d]:downs[j]){int s=(m>>i&1)?-3:3;y+=s*ns[j][i]*q[base+d];}}
maxa=max(maxa,abs(y));count[r]++;X w=weights[j];add(moment[r][0],w,x,x);add(moment[r][1],w,x,y);add(moment[r][2],w,y,y);}}
array<X,3> total{};for(int r=0;r<6;r++){cout<<r<<" "<<count[r];for(int k=0;k<3;k++){cout<<" "<<fmt(moment[r][k]);assert(!__builtin_add_overflow(total[k],moment[r][k],&total[k]));}cout<<endl;}cout<<"total";for(auto x:total)cout<<" "<<fmt(x);cout<<endl;cout<<"peak Aq "<<maxa<<endl;
}
