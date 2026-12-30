#include <bits/stdc++.h>
using namespace std;
using I=long long; using X=__int128; 
using T=array<int,8>;
vector<T> ns;vector<int> ranks;vector<I> weights;unordered_map<int,int> enc;int p[8];I fac[12]; 
int code(T n){int k=0;for(int i=0;i<8;i++)k+=n[i]*p[i];return k;}
void enumrank(T& n,int i,int left,int r){if(i==7){n[i]=left;enc[code(n)]=ns.size();ns.push_back(n);ranks.push_back(r);I w=fac[11];for(int v:n)w/=fac[v];weights.push_back(w);return;} for(n[i]=0;n[i]<=left;n[i]++)enumrank(n,i+1,left-n[i],r);}
string out(X z){if(z<0)return "-"+out(-z);if(z==0)return "0";string s;while(z){s.push_back('0'+z%10);z/=10;}reverse(s.begin(),s.end());return s;}
int main(){p[0]=1;for(int i=1;i<8;i++)p[i]=p[i-1]*12;fac[0]=1;for(int i=1;i<12;i++)fac[i]=fac[i-1]*i;T n{};for(int r=0;r<=11;r++)enumrank(n,0,r,r);
int mi[256];vector<int> masks;for(int m=0;m<256;m++)if(__builtin_popcount((unsigned)m)==4)mi[m]=masks.size(),masks.push_back(m);
int N=ns.size();vector<I> q(70*N,LLONG_MIN),v(70*N);
ifstream in("trial.txt");int m;I u;long long nrep=0;
while(in>>m){for(int&i:n)in>>i;in>>u; nrep++;for(int sg:{-1,1})for(int rot=0;rot<8;rot++){T t;int h=0;for(int i=0;i<8;i++){int j=(rot+sg*i+8)%8;t[j]=n[i];h|=((m>>i)&1)<<j;}auto k=mi[h]*N+enc.at(code(t));assert(q[k]==LLONG_MIN||q[k]==u);q[k]=u;}}
size_t assigned=0;for(int a=0;a<70;a++)for(int j=0;j<N;j++){I &s=q[a*N+j];if(ranks[j]<=10){assert(s!=LLONG_MIN);assigned++;}else{assert(s==LLONG_MIN);s=0;}}
cout<<"census "<<N<<" representatives "<<nrep<<" expanded "<<assigned<<endl;
vector<vector<int>> hop(70);for(int a=0;a<70;a++){m=masks[a];for(int i=0;i<8;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+8)%8;if(!(m>>j&1)){int par=abs(i-j)==7;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hop[a].push_back(mi[m^(1<<i)^(1<<j)]);}}}
for(int a=0;a<70;a++){m=masks[a];for(int j=0;j<N;j++){int r=ranks[j],k=a*N+j;I x=q[k];if(!x)continue;v[k]+=(4*r-18)*x;for(int b:hop[a])v[b*N+j]-=4*x;int c=code(ns[j]);for(int i=0;i<8;i++){int s=(m>>i&1)?-3:3; if(r<11)v[a*N+enc.at(c+p[i])]+=s*(ns[j][i]+1)*x;if(ns[j][i])v[a*N+enc.at(c-p[i])]+=s*x;}}}
X norm=0,h=0,sq=0,ext=0;long long expanded=0;for(int a=0;a<70;a++)for(int j=0;j<N;j++){int k=a*N+j;X x=q[k],y=v[k],w=weights[j];norm+=w*x*x;h+=w*x*y;sq+=w*y*y;if(ranks[j]==11){ext+=w*y*y;expanded++;}}
cout<<out(norm)<<"\n"<<out(h)<<"\n"<<out(sq)<<"\n"<<out(ext)<<"\n"<<expanded<<endl;
assert(out(norm)=="10846431479180685183458962640");
assert(out(h)=="-494083648826721732081304751200");
assert(out(sq)=="22507183190375449087645055469504");
assert(out(ext)=="365855429384255829800881440");
}
