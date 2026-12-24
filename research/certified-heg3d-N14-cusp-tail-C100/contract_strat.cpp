#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <cassert>
#include <cstdint>
#include <string>
using namespace std;using I=__int128_t;using D=array<uint16_t,14>;using P=array<int,3>;using Key=array<uint16_t,12>;
void add(I&a,I b){I x;assert(!__builtin_add_overflow(a,b,&x));a=x;}
string dec(I x){if(!x)return "0";bool neg=x<0;__uint128_t n=neg?__uint128_t(-(x+1))+1:x;string s;while(n){s+=char('0'+n%10);n/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
int norm(P p){return p[0]*p[0]+p[1]*p[1]+p[2]*p[2];}
struct State{D d;int64_t c;int typ;};struct Entry{Key k;uint32_t idx;uint16_t a,b;int8_t s;};
int main(int argc,char**argv){
 assert(argc==3);int C=atoi(argv[1]),m=sqrt(C);vector<P> k;
 for(int x=-m;x<=m;x++)for(int y=-m;y<=m;y++)for(int z=-m;z<=m;z++)if(norm({x,y,z})<=C)k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](P a,P b){return make_pair(norm(a),a)<make_pair(norm(b),b);});int K=k.size();
 auto diff=[&](int i,int j){auto a=k[i%K],b=k[j%K];return norm({a[0]-b[0],a[1]-b[1],a[2]-b[2]});};auto same=[&](int i,int j){return i/K==j/K;};
 vector<State> st;set<D> unique;ifstream f(argv[2]);int64_t c0,c1;
 I Z[6]={},T[6]={};vector<vector<I>> V(6,vector<I>(4*C+1));
 while(f>>c0){assert(f>>c1);assert(!(c0&&c1));int typ=(c1!=0);int64_t c=c0+c1;assert(abs(c)<=1000000000000LL);D d;int up=0,ts=0;P mom={};
  for(auto &x:d){int j;assert(f>>j&&j>=0&&j<2*K);x=j;up+=(j<K);auto p=k[j%K];ts+=norm(p);for(int h=0;h<3;h++)mom[h]+=p[h];}
  assert(is_sorted(d.begin(),d.end())&&adjacent_find(d.begin(),d.end())==d.end());assert(up==7&&norm(mom)==0);assert(unique.insert(d).second);
  if(typ){int ex=0;for(int x:d)ex+=(x%K>=7);typ=(ex==2?1:2);}
  int s=(typ==0?0:typ==1?3:5);I sq=I(c)*c;add(Z[s],sq);add(T[s],sq*ts);
  for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)if(same(d[i],d[j]))add(V[s][diff(d[i],d[j])],-sq);
  st.push_back({d,c,typ});
 }
 unique.clear();vector<Entry> ent;ent.reserve(st.size()*91);
 for(uint32_t idx=0;idx<st.size();idx++){auto &d=st[idx].d;if(st[idx].c==0)continue;
  for(int i=0;i<14;i++)for(int j=i+1;j<14;j++){Entry e{};e.idx=idx;e.a=d[i];e.b=d[j];e.s=((i+j-1)&1)?-1:1;int p=0;for(int t=0;t<14;t++)if(t!=i&&t!=j)e.k[p++]=d[t];ent.push_back(e);}
 }
 cerr<<"states "<<st.size()<<" keys "<<ent.size()<<" bytes "<<ent.size()*sizeof(Entry)<<"\n";
 sort(ent.begin(),ent.end(),[](Entry const&a,Entry const&b){return a.k<b.k;});
 cerr<<"sorted\n";long long terms[6]={};size_t maxgroup=0;
 for(size_t i=0,j;i<ent.size();i=j){
  j=i+1;while(j<ent.size()&&ent[i].k==ent[j].k)j++;
  maxgroup=max(maxgroup,j-i);
  for(size_t t=i;t<j;t++)for(size_t u=t+1;u<j;u++){
   auto a=ent[t],b=ent[u];assert(a.idx!=b.idx&&a.a!=b.a&&a.a!=b.b&&a.b!=b.a&&a.b!=b.b);
   int d=same(a.a,b.a)&&same(a.b,b.b)?diff(a.a,b.a):0,e=same(a.a,b.b)&&same(a.b,b.a)?diff(a.a,b.b):0;if(d==e)continue;
   int x=st[a.idx].typ,y=st[b.idx].typ;if(x>y)swap(x,y);int typ=(x==0?y:x==1?y+2:5);I w=I(st[a.idx].c)*st[b.idx].c*(2*a.s*b.s);
   if(d)add(V[typ][d],w);if(e)add(V[typ][e],-w);terms[typ]++;
  }
 }
 for(int s=0;s<6;s++){ofstream o("contract"+to_string(s)+".txt");o<<st.size()<<" "<<dec(Z[s])<<" "<<dec(T[s])<<"\n";for(int i=1;i<=4*C;i++)if(V[s][i])o<<i<<" "<<dec(V[s][i])<<"\n";}
 cerr<<"terms ";for(auto t:terms)cerr<<t<<" ";cerr<<"maxgroup "<<maxgroup<<"\n";
}
