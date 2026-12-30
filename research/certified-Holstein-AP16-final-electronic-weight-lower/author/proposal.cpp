#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <vector>
using namespace std;
constexpr int M=65535,N=16,K=17;
int rot(int s){return ((s<<1)&M)|(s>>15);}
int rev(int s){int r=0;for(int i=0;i<N;++i)r=(r<<1)|((s>>i)&1);return r;}
int canon(int s){int mn=M;for(int k=0;k<N;k++,s=rot(s))mn=min({mn,s,rev(s),s^M,rev(s)^M});return mn;}
int car(int s,int i,int j){int p=0;for(int a=min(i,j)+1;a<max(i,j);a++)p+=(s>>a)&1;return (p%2?-1:1)*(abs(i-j)==N-1?-1:1);}
int main(){
 vector<int> rep; vector<int> rid(65536,-1); vector<int> cp(65536,-1);
 int raw=0,visits=0;
 for(int s=0;s<=M;s++)if(__builtin_popcount((unsigned)s)==8){++raw;cp[s]=canon(s);if(cp[s]==s){rid[s]=rep.size();rep.push_back(s);}for(int i=0;i<N;i++){int j=(i+1)%N;if(((s>>i)^(s>>j))&1){++visits;assert(car(s,i,j)==1);}}}
 assert(raw==12870&&visits==109824&&rep.size()==257);
 for(int s=0;s<=M;s++)if(cp[s]!=-1){rid[s]=rid[cp[s]];assert(rid[s]>=0);}
 vector<array<int,N>> edge(rep.size());vector<int> counts(rep.size());
 for(int s=0;s<=M;s++)if(rid[s]!=-1)counts[rid[s]]++;
 for(int r=0;r<(int)rep.size();r++){int s=rep[r];for(int i=0;i<N;i++){int j=(i+1)%N;edge[r][i]=((s>>i)^(s>>j))&1?rid[s^(1<<i)^(1<<j)]:-1;}}
 ofstream graph("graph.tsv");for(int r=0;r<(int)rep.size();r++){graph<<rep[r]<<'\t'<<counts[r];for(int i:edge[r])graph<<'\t'<<i;graph<<'\n';}
 double shift;ifstream sh("proposal-shift.tsv");sh>>shift;assert(sh.good()&&isfinite(shift)&&shift>32);
 
 double corrected[K][K];ifstream cf("proposal-pairs.tsv");
 for(int l=0;l<K;l++)for(int k=0;k<K;k++){int i,j;cf>>i>>j>>corrected[l][k];assert(cf.good()&&i==l-8&&j==k-8&&isfinite(corrected[l][k]));}
 
 array<double,K> unary{}; array<double,33> power{};
 ifstream uf("proposal-unary.tsv");for(int k=-8;k<=8;k++){int i;uf>>i>>unary[k+8];assert(uf.good()&&i==k&&isfinite(unary[k+8]));}
 ifstream pf("proposal-edges.tsv");for(int j=-16;j<=16;j++){int i;pf>>i>>power[j+16];assert(pf.good()&&i==j&&isfinite(power[j+16])&&power[j+16]>0);}
 vector<double>w(rep.size()),nw(rep.size());ifstream seed("seed-q.tsv");
 for(int i=0;i<(int)rep.size();i++){int s;long long val;seed>>s>>val;assert(seed.good()&&s==rep[i]&&val>0&&val<=1000000000000LL);w[i]=val/1000000000000.0;}
 assert(*max_element(w.begin(),w.end())==1);
 ofstream it("iterations.tsv");it<<setprecision(17);
 for(int step=1;step<=80;step++){
  for(int r=0;r<(int)rep.size();r++){
   array<double,K> u{}; for(int k=0;k<K;k++)u[k]=unary[k]*w[r];
   double ee[N][K][K];for(int i=0;i<N;i++)for(int l=0;l<K;l++)for(int k=0;k<K;k++){
       const double x=(l-8)/8.0,y=(k-8)/8.0;
       const int sig=edge[r][i]<0?1:-1;
       const double corr=0;
       const double quart=w[r]*corrected[l][k];
       ee[i][l][k]=corr+quart+(edge[r][i]<0?0:power[l+k]*w[edge[r][i]]);
   }
   double best=-numeric_limits<double>::infinity();
   for(int k0=0;k0<K;k0++){
    array<double,K> v,nv;v.fill(-numeric_limits<double>::infinity());v[k0]=u[k0];
    for(int i=1;i<N;i++){for(int k=0;k<K;k++){double mx=-numeric_limits<double>::infinity();for(int l=0;l<K;l++)mx=max(mx,v[l]+ee[i-1][l][k]);nv[k]=u[k]+mx;}v=nv;}
    for(int k=0;k<K;k++)best=max(best,v[k]+ee[N-1][k][k0]);
   }
   nw[r]=shift*w[r]+best;assert(isfinite(nw[r])&&nw[r]>0);
  }
  double norm=*max_element(nw.begin(),nw.end());assert(isfinite(norm)&&norm>0);
  for(double &x:nw){x/=norm;assert(isfinite(x)&&x>0);}
  w.swap(nw);
  it<<step<<'\t'<<norm<<'\t'<<*min_element(w.begin(),w.end())<<'\t'<<*max_element(w.begin(),w.end())<<'\n';
 }
 ofstream out("native.tsv");out<<setprecision(17);for(int i=0;i<(int)rep.size();i++)out<<rep[i]<<'\t'<<w[i]<<'\n';
}
