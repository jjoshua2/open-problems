#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using Z=mpz_class;using T=array<int,7>;
U p[7];I fac[15];vector<T> occ;vector<int> rankv;vector<I> weight;unordered_map<U,int> ix;
int W[]={12,29,38,42,38,29,12},E[]={10,33,57,57,33,10};
U key(T const&t){U v=0;for(int j=0;j<7;j++)v+=p[j]*t[j];return v;}
void en(T&t,int j,int left,int r){if(j==6){t[j]=left;assert(ix.emplace(key(t),occ.size()).second);occ.push_back(t);rankv.push_back(r);I w=fac[14];for(int x:t){assert(w%fac[x]==0);w/=fac[x];}weight.push_back(w);return;}for(t[j]=0;t[j]<=left;t[j]++)en(t,j+1,left-t[j],r);}
int refl(int m){int b=0;for(int j=0;j<7;j++)b|=((m>>j)&1)<<(6-j);return b;}
U packed(int m,T const&t){U k=(U)m<<28;for(int j=0;j<7;j++)k|=(U)t[j]<<(4*j);return k;}
int main(){
for(int j=0;j<7;j++)p[j]=j?17*p[j-1]:1;fac[0]=1;for(int j=1;j<=14;j++)fac[j]=fac[j-1]*j;T t{};for(int r=0;r<=14;r++)en(t,0,r,r);
int n=occ.size();assert(n==116280);
vector<int> masks;array<int,128> mi{};for(int m=0;m<128;m++)if(__builtin_popcount((unsigned)m)==3){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==35);
vector<vector<pair<int,int>>> hop(35);size_t hopcount=0;
for(int a=0;a<35;a++){int m=masks[a];vector<int> old;for(int j=0;j<7;j++)if(m>>j&1)old.push_back(j);vector<int> rr;for(int j:old)rr.push_back(6-j);int inv=0;for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)inv+=(rr[i]>rr[j]);assert(inv==3);
for(int j=0;j<6;j++){int v=(m>>j)&3;if(v==1||v==2){int i=v==1?j:j+1,k=v==1?j+1:j;int u=m^(1<<i);int s=__builtin_popcount((unsigned)(m&((1<<i)-1)))+__builtin_popcount((unsigned)(u&((1<<k)-1)));assert(s%2==0);hop[a].emplace_back(mi[u|(1<<k)],j);hopcount++;}}}
vector<I> q((size_t)n*35,LLONG_MIN),aq((size_t)n*35);
ifstream in("/tmp/ap16_seven_local_upper/q.tsv");U k,last=0;I x,peak=0;size_t reps=0,expanded=0,links=0;array<size_t,15> rr{};
while(in>>k>>x){assert(k>last);last=k;int m=k>>28;T t{};for(int j=0;j<7;j++)t[j]=(k>>(4*j))&15;int r=accumulate(t.begin(),t.end(),0);assert(r<=14&&__builtin_popcount((unsigned)m)==3);
T z=t;reverse(z.begin(),z.end());int mr=refl(m);assert(k<=packed(mr,z));
auto put=[&](int a,T const& tt){size_t i=(size_t)mi[a]*n+ix.at(key(tt));assert(q[i]==LLONG_MIN||q[i]==x);if(q[i]==LLONG_MIN){q[i]=x;expanded++;}};
put(m,t);put(mr,z);reps++;rr[r]++;peak=max(peak,abs(x));links+=hop[mi[m]].size()+count_if(t.begin(),t.end(),[](int x){return x>0;})+(r<14?7:0);
}
assert(reps==2035710&&expanded==4069800&&peak<=1000000000000LL);
for(I x:q)assert(x!=LLONG_MIN);
cout<<"census "<<n<<" "<<reps<<" "<<expanded<<" maxq "<<peak<<" representative links "<<links<<" electronic hops "<<hopcount<<endl;
vector<array<int,14>> nb(n);for(int j=0;j<n;j++){U k=key(occ[j]);for(int h=0;h<7;h++){nb[j][h]=occ[j][h]?ix.at(k-p[h]):-1;nb[j][h+7]=rankv[j]<14?ix.at(k+p[h]):-1;}}
for(int a=0;a<35;a++){int m=masks[a];size_t base=(size_t)a*n;for(int j=0;j<n;j++){I x=q[base+j];if(!x)continue;int diag=450;for(int h=0;h<7;h++)diag+=4*W[h]*occ[j][h];aq[base+j]+=diag*x;
for(auto [b,h]:hop[a])aq[(size_t)b*n+j]-=4*E[h]*x;
for(int h=0;h<7;h++){int s=(m>>h&1)?-3*W[h]:3*W[h];if(nb[j][h]>=0)aq[base+nb[j][h]]+=s*x;if(nb[j][h+7]>=0)aq[base+nb[j][h+7]]+=s*(occ[j][h]+1)*x;}}
}
array<array<Z,2>,15> moment{};array<size_t,15> counts{};I maxa=0;
for(int a=0;a<35;a++)for(int j=0;j<n;j++){size_t k=(size_t)a*n+j;int r=rankv[j];long x=q[k],y=aq[k];Z w((long)weight[j]);moment[r][0]+=w*x*x;moment[r][1]+=w*x*y;counts[r]++;maxa=max(maxa,abs((I)y));}
array<Z,2> total{};for(int r=0;r<=14;r++){cout<<r<<" "<<rr[r]<<" "<<counts[r];for(int i=0;i<2;i++){cout<<" "<<moment[r][i];total[i]+=moment[r][i];}cout<<endl;}cout<<"total "<<total[0]<<" "<<total[1]<<" peakAq "<<maxa<<endl;
}
