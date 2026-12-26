// Independent literal ordered CAR term contraction of finite spinful plane-wave states.
// stdin files: basis sorted spin-orbital indices; decimal arbitrary signed integer coefficients.
// Split index oldCount retained for old-old / old-new / new-new independent counts.
// Interaction groups include exact 1/2 two-body and ordered bra/ket factors; no floating point.
#include <array>
#include <vector>
#include <tuple>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <gmpxx.h>
#include <cstdint>
#include <string>
using namespace std;using Z=mpz_class;
constexpr int W=16;
using Bits=array<uint64_t,W>;
struct K{int x,y,z;int e()const{return x*x+y*y+z*z;}};
int diff(K a,K b){return (a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y)+(a.z-b.z)*(a.z-b.z);}
int main(int argc,char**argv){
 assert(argc==5);int C=atoi(argv[1]),N=38,oldCount=atoi(argv[4]);
 vector<K> k;int hi=0;while((hi+1)*(hi+1)<=C)hi++;
 for(int x=-hi;x<=hi;x++)for(int y=-hi;y<=hi;y++)for(int z=-hi;z<=hi;z++)if(x*x+y*y+z*z<=C)k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](K a,K b){return make_tuple(a.e(),a.x,a.y,a.z)<make_tuple(b.e(),b.x,b.y,b.z);});
 int M=k.size();assert(2*M<=64*W);
 vector<vector<int>> occ;vector<Bits> state;ifstream fin(argv[2]);assert(fin);
 int i;while(fin>>i){
  vector<int> v{i};for(int j=1;j<N;j++){assert(fin>>i);v.push_back(i);}
  assert(is_sorted(v.begin(),v.end())&&adjacent_find(v.begin(),v.end())==v.end()&&v.front()>=0&&v.back()<2*M);
  Bits b{};int spin=0,x=0,y=0,z=0;
  for(int j:v){b[j/64]|=1ULL<<(j%64);spin+=j<M;x+=k[j%M].x;y+=k[j%M].y;z+=k[j%M].z;}
  assert(spin==19&&x==0&&y==0&&z==0);occ.push_back(v);state.push_back(b);
 }
 assert(fin.eof()&&!occ.empty()&&oldCount>0&&oldCount<=(int)occ.size());
 auto copies=state;sort(copies.begin(),copies.end());assert(adjacent_find(copies.begin(),copies.end())==copies.end());
 ifstream co(argv[3]);assert(co);vector<Z> amp;string z;while(co>>z)amp.emplace_back(z,10);
 assert(co.eof()&&amp.size()==occ.size());
 Z norm[3]{},T[3]{};array<vector<Z>,3> V;for(auto &v:V)v.resize(4*C+1);
 auto ctype=[&](size_t a,size_t b){return a<(size_t)oldCount?(b<(size_t)oldCount?0:1):2;};
 for(size_t a=0;a<occ.size();a++){
  int g=ctype(a,a);Z a2=amp[a]*amp[a];norm[g]+=a2;
  for(int i:occ[a])T[g]+=a2*k[i%M].e();
  // Literal diagonal ordered swaps from normal ordered operator; q=0 direct term excluded.
  for(int p:occ[a])for(int q:occ[a])if(p<q&&p/M==q/M){
   int d=diff(k[p%M],k[q%M]);assert(d>0);V[g][d]-=a2;
  }
 }
 auto ann=[](vector<int>&o,int p){auto t=lower_bound(o.begin(),o.end(),p);assert(t!=o.end()&&*t==p);int s=(t-o.begin())%2?-1:1;o.erase(t);return s;};
 auto cre=[](vector<int>&o,int p){auto t=lower_bound(o.begin(),o.end(),p);assert(t==o.end()||*t!=p);int s=(t-o.begin())%2?-1:1;o.insert(t,p);return s;};
 long long raw_pairs[3]{},nonzero_pairs[3]{},ordered_terms[3]{};
 for(size_t a=0;a<occ.size();a++)for(size_t b=a+1;b<occ.size();b++){
  int g=ctype(a,b),nchange=0;
  for(int j=0;j<W;j++){nchange+=__builtin_popcountll(state[a][j]^state[b][j]);if(nchange>4)break;}
  assert(nchange!=0&&nchange!=2);if(nchange!=4)continue;
  raw_pairs[g]++;
  vector<int> src,dst;
  for(int j=0;j<W;j++){
   uint64_t u=state[a][j]&~state[b][j],v=state[b][j]&~state[a][j];
   while(u){int p=__builtin_ctzll(u);u&=u-1;src.push_back(64*j+p);}
   while(v){int p=__builtin_ctzll(v);v&=v-1;dst.push_back(64*j+p);}
  }
  assert(src.size()==2&&dst.size()==2);
  // Explicit ordered p,q,r,s mappings for a†_r a†_s a_q a_p.
  // H interaction 1/2, expectation includes conjugate reverse pair ×2, cancel.
  int transfer[4]{},sgn[4]{},nterm=0;
  for(int u=0;u<2;u++)for(int v=0;v<2;v++){
   int p=src[u],q=src[1-u],r=dst[v],s=dst[1-v];
   if(p/M!=r/M||q/M!=s/M)continue;
   assert(k[p%M].x+k[q%M].x==k[r%M].x+k[s%M].x&&k[p%M].y+k[q%M].y==k[r%M].y+k[s%M].y&&k[p%M].z+k[q%M].z==k[r%M].z+k[s%M].z);
   int d=diff(k[p%M],k[r%M]);assert(d>0);
   auto tmp=occ[a];int sign=ann(tmp,p);sign*=ann(tmp,q);sign*=cre(tmp,s);sign*=cre(tmp,r);assert(tmp==occ[b]);
   transfer[nterm]=d;sgn[nterm]=sign;nterm++;
  }
  assert(nterm==2||nterm==4);ordered_terms[g]+=nterm;
  // Combine same-d signs exactly; as a further oracle nonzero count after cancellations.
  bool nonzero=false;Z w=amp[a]*amp[b];
  for(int i=0;i<nterm;i++){
   bool first=true;for(int j=0;j<i;j++)if(transfer[i]==transfer[j])first=false;
   if(!first)continue;int s=0;for(int j=0;j<nterm;j++)if(transfer[i]==transfer[j])s+=sgn[j];
   if(s){nonzero=true;V[g][transfer[i]]+=s*w;}
  }
  if(nonzero)nonzero_pairs[g]++;
 }
 Z n=norm[0]+norm[2],t=T[0]+T[2];assert(n>0&&norm[1]==0&&T[1]==0);
 cout<<occ.size()<<" "<<n<<" "<<t<<"\n";
 for(int d=1;d<=4*C;d++){Z v=V[0][d]+V[1][d]+V[2][d];if(v!=0)cout<<d<<" "<<v<<"\n";}
 for(int g=0;g<3;g++)cerr<<"group "<<g<<" norm "<<norm[g]<<" T "<<T[g]<<" raw_pairs "<<raw_pairs[g]<<" nonzero_pairs "<<nonzero_pairs[g]<<" ordered_terms "<<ordered_terms[g]<<"\n";
}
