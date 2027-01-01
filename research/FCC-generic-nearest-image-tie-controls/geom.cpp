#include <array>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <climits>
using V=std::array<int,3>;
static int sq(V a){return a[0]*a[0]+a[1]*a[1]+a[2]*a[2];}
static int wrap(int a){int r=(a+10)%20; if(r<0)r+=20;return r-10;}
static V stable(V a,bool legacy=false){for(auto &x:a)x=wrap(x);V m={abs(a[0]),abs(a[1]),abs(a[2])};int low=0;for(int k=1;k<3;k++)if(m[k]<m[low])low=k; if(m[0]+m[1]+m[2]-m[low]>10){for(int k=0;k<3;k++)if(legacy?m[k]>m[low]:k!=low)a[k]-=a[k]<0?-10:10;}return a;}
static std::array<int,2> oracle(V a){for(auto &x:a)x=wrap(x);int best=INT_MAX,count=0; for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){if((abs(i)+abs(j)+abs(k))%2)continue;int val=sq({a[0]-10*i,a[1]-10*j,a[2]-10*k});if(val<best){best=val;count=1;}else if(val==best)count++;}return {best,count};}
static void req(bool x,const char* what,V a){if(!x){std::fprintf(stderr,"FAIL %s (%d,%d,%d)\n",what,a[0],a[1],a[2]);std::exit(1);}}
int main(){long long n=0,trans=0,sym=0,multi=0,old_fail=0,eligible=0,old_spurious=0,checksum=0;const V translations[]={{20,0,0},{-20,0,0},{0,20,0},{0,0,-20},{10,10,0},{10,0,-10},{0,-10,10},{-10,-10,0}};for(int i=-10;i<=10;i++)for(int j=-10;j<=10;j++)for(int k=-10;k<=10;k++){V a={i,j,k},v=stable(a);auto o=oracle(a);int d=sq(v),old=sq(stable(a,true)),par=0;for(int h=0;h<3;h++){req((a[h]-v[h])%10==0,"half lattice",a);par+=(a[h]-v[h])/10;}req(par%2==0,"FCC parity",a);req(d==o[0],"13-image distance",a);req(o[1]==1||d>=50,"inside cutoff nonunique",a);if(o[1]>1)multi++;if(d<50)eligible++;if(old!=d)old_fail++;if(old<50&&d>=50)old_spurious++;checksum+=d;n++;
V perm={0,1,2};do{for(int s=0;s<8;s++){V b;for(int h=0;h<3;h++)b[h]=((s>>h)&1?-1:1)*a[perm[h]];req(sq(stable(b))==d,"signed axis permutation",a);sym++;}}while(std::next_permutation(perm.begin(),perm.end()));for(auto t:translations){V b={a[0]+t[0],a[1]+t[1],a[2]+t[2]};req(sq(stable(b))==d,"FCC translation",a);trans++;}}
V t={8,4,4},u={6,6,6};req(sq(stable(t,true))==36&&sq(stable(t))==56,"two-equal negative control",t);req(sq(stable(u,true))==108&&sq(stable(u))==68,"all-equal negative control",u);std::printf("{\"points\":%lld,\"signed_permutations\":%lld,\"translations\":%lld,\"nearest_multi\":%lld,\"strict_inside\":%lld,\"legacy_fail\":%lld,\"legacy_spurious_inside\":%lld,\"dist_checksum\":%lld,\"fixed_controls\":2}\n",n,sym,trans,multi,eligible,old_fail,old_spurious,checksum);}
