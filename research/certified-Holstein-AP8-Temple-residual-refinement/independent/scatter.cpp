#include <bits/stdc++.h>
using namespace std;
using I=long long; using X=__int128; 
using T=array<int,8>;
vector<T> ns;vector<int> ranks;vector<I> weights;unordered_map<int,int> enc;int p[8];I fac[13]; 
int code(T n){int k=0;for(int i=0;i<8;i++)k+=n[i]*p[i];return k;}
void enumrank(T& n,int i,int left,int r){if(i==7){n[i]=left;enc[code(n)]=ns.size();ns.push_back(n);ranks.push_back(r);I w=fac[12];for(int v:n)w/=fac[v];weights.push_back(w);return;} for(n[i]=0;n[i]<=left;n[i]++)enumrank(n,i+1,left-n[i],r);}
string out(X z){if(z<0)return "-"+out(-z);if(z==0)return "0";string s;while(z){s.push_back('0'+z%10);z/=10;}reverse(s.begin(),s.end());return s;}
int main(){p[0]=1;for(int i=1;i<8;i++)p[i]=p[i-1]*13;fac[0]=1;for(int i=1;i<13;i++)fac[i]=fac[i-1]*i;T n{};for(int r=0;r<=12;r++)enumrank(n,0,r,r);
int mi[256];vector<int> masks;for(int m=0;m<256;m++)if(__builtin_popcount((unsigned)m)==4)mi[m]=masks.size(),masks.push_back(m);
int N=ns.size();vector<I> q(70*N,LLONG_MIN),v(70*N),z(70*N);
ifstream in("/tmp/ap8_peer/trial.txt");int m;I u;long long nrep=0;
while(in>>m){for(int&i:n)in>>i;in>>u; nrep++;for(int sg:{-1,1})for(int rot=0;rot<8;rot++){T t;int h=0;for(int i=0;i<8;i++){int j=(rot+sg*i+8)%8;t[j]=n[i];h|=((m>>i)&1)<<j;}auto k=mi[h]*N+enc.at(code(t));assert(q[k]==LLONG_MIN||q[k]==u);q[k]=u;}}
size_t assigned=0;for(int a=0;a<70;a++)for(int j=0;j<N;j++){I &s=q[a*N+j];if(ranks[j]<=10){assert(s!=LLONG_MIN);assigned++;}else{assert(s==LLONG_MIN);s=0;}}
cout<<"census "<<N<<" representatives "<<nrep<<" expanded "<<assigned<<endl;
vector<vector<int>> hop(70);for(int a=0;a<70;a++){m=masks[a];for(int i=0;i<8;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+8)%8;if(!(m>>j&1)){int par=abs(i-j)==7;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hop[a].push_back(mi[m^(1<<i)^(1<<j)]);}}}

auto apply=[&](const vector<I>& q, vector<I>& v,int maxrank){
I peak=0;for(I x:q)peak=max(peak,abs(x));assert(peak<LLONG_MAX/1000);cerr<<"peak input "<<peak<<" bound "<<peak*1000<<endl;
for(int a=0;a<70;a++){m=masks[a];for(int j=0;j<N;j++){int r=ranks[j],k=a*N+j;I x=q[k];if(!x)continue;assert(r<=maxrank);v[k]+=(4*r-18)*x;for(int b:hop[a])v[b*N+j]-=4*x;int c=code(ns[j]);for(int i=0;i<8;i++){int s=(m>>i&1)?-3:3; if(r<12)v[a*N+enc.at(c+p[i])]+=s*(ns[j][i]+1)*x;if(ns[j][i])v[a*N+enc.at(c-p[i])]+=s*x;}}}
};
apply(q,v,10);apply(v,z,11);
array<array<X,6>,13> moments{};array<long long,13> expanded{};
auto add=[&](X&sum,X w,X x,X y){ X tmp,term;assert(!__builtin_mul_overflow(w,x,&tmp));assert(!__builtin_mul_overflow(tmp,y,&term));assert(!__builtin_add_overflow(sum,term,&sum));};
for(int a=0;a<70;a++)for(int j=0;j<N;j++){int k=a*N+j,r=ranks[j];X x=q[k],y=v[k],t=z[k],w=weights[j];expanded[r]++;
auto &s=moments[r];add(s[0],w,x,x);add(s[1],w,x,y);add(s[2],w,y,y);add(s[3],w,y,t);add(s[4],w,t,t);add(s[5],w,x,t);}
array<X,6> total{};
for(int r=0;r<13;r++){cout<<r<<" "<<expanded[r];for(int i=0;i<6;i++){cout<<" "<<out(moments[r][i]);assert(!__builtin_add_overflow(total[i],moments[r][i],&total[i]));}cout<<endl;}
cout<<"total";for(auto x:total)cout<<" "<<out(x);cout<<endl;assert(total[2]==total[5]);
}
