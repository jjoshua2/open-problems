#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/sha.h>
using namespace std;using K=uint64_t;using U=uint32_t;using I=int64_t;using Z=mpz_class;using F=mpq_class;
constexpr K BMask=(1ULL<<49)-1;constexpr U MISS=UINT32_MAX;constexpr I S12=1000000000000LL,S14=100000000000000LL;
K p[7];I L,W[7],T[6],edgePh[7][72],costP[7][2][71];
struct Params{I budget,phi,shift;Z den,base;array<Z,6> hop;array<array<Z,71>,7> cost,up,dn;};
array<Params,128> pars;
array<int,7> decode(K k){array<int,7>a{};K t=k&BMask;for(int j=0;j<7;j++){a[j]=t%73;t/=73;}assert(!t);return a;}
K packed(K k){K v=(k>>49)<<49;auto a=decode(k);for(int j=0;j<7;j++)v|=(K)a[j]<<(7*j);return v;}
template<class Fn>void ngh(K k,Fn f){int e=k>>49;K t=k&BMask;auto a=decode(k);
 for(int j=0;j<6;j++){int v=(e>>j)&3;if(v==1||v==2)f((K(e^(3<<j))<<49)|t,T[j],0,j,0);}
 for(int j=0;j<7;j++)if(e>>j&1){int r=a[j];assert(r<=70);if(r)f(k-p[j],edgePh[j][r],1,j,r);if(r<70)f(k+p[j],edgePh[j][r+1],2,j,r);}
}
I ceilScaled(F x,I scale){assert(x>=0);Z z=x.get_num()*scale,den=x.get_den(),v;mpz_cdiv_q(v.get_mpz_t(),z.get_mpz_t(),den.get_mpz_t());assert(v.fits_slong_p()&&v>=0);return v.get_si();}
void sector(ifstream& in,int n,size_t Pn,size_t Qn,size_t EPP,size_t EPQ,int ne){
 vector<int> es;for(int k=0;k<ne;k++){int e;in>>e;Params& a=pars[e];in>>a.budget>>a.phi>>a.shift>>a.den>>a.base;for(auto&v:a.hop)in>>v;for(auto ar:{&a.cost,&a.up,&a.dn})for(auto& r:*ar)for(auto&v:r)in>>v;es.push_back(e);}
 vector<K> pk,qk;pk.reserve(Pn);qk.reserve(Qn);unordered_map<K,U> pm,qm;pm.reserve(Pn*1.2);qm.reserve(Qn*1.2);
 // Independent base73 physical coordinates, fixed immutable witness row order: electron then lex occupations.
 for(int e:es){I suff[8]{};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);
 auto rec=[&](auto&& self,int j,I b,K k)->void{if(j==7){K keyv=(K(e)<<49)|k;assert(pm.emplace(keyv,pk.size()).second);pk.push_back(keyv);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=b)self(self,j+1,b-v,k+p[j]*r);}};rec(rec,0,pars[e].budget,0);
 }assert(pk.size()==Pn);
 vector<I> witness;bool has=n<3;ifstream wf("/tmp/ap16_weighted_seven_pair/witness-n"+to_string(n)+".txt");
 if(has){I q;while(wf>>q){assert(q>0);witness.push_back(q);}assert(witness.size()==Pn);}else assert(!wf);
 vector<Z> qs12,qs14;if(has)qs12.reserve(Qn);
 size_t pp=0,pq=0;
 for(size_t i=0;i<pk.size();i++)ngh(pk[i],[&](K k,I f,int kind,int j,int r){if(pm.find(k)!=pm.end())pp++;else{pq++;auto [it,newq]=qm.emplace(k,qk.size());if(newq){qk.push_back(k);if(has)qs12.emplace_back(0);}if(has)qs12[it->second]+=Z(f)*witness[i];}});
 assert(qk.size()==Qn&&pp==EPP&&pq==EPQ);cout<<"census "<<n<<" "<<Pn<<" "<<Qn<<" "<<pp<<" "<<pq<<endl;
 vector<Z> dq(Qn);
 for(size_t i=0;i<Qn;i++){K k=qk[i];int e=k>>49;auto occ=decode(k);auto& a=pars[e];Z v=a.base;for(int j=0;j<7;j++)v+=a.cost[j][occ[j]];
 assert(1000*v>Z(n<3?634:184)*a.den);
 // Missing Q->P contributions from independent Q-side traversal.
 ngh(k,[&](K kk,I, int kind,int j,int r){if(pm.find(kk)!=pm.end())v+=(kind==0?a.hop[j]:kind==1?a.dn[j][r]:a.up[j][r]);});assert(v>0);dq[i]=move(v);
 }

// Exact graph, independent union-find, retain canonical packed order only for hash.
vector<U> parent(Qn),sizes(Qn,1);iota(parent.begin(),parent.end(),0);
auto root=[&](U i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;};
auto unite=[&](U a,U b){a=root(a);b=root(b);if(a==b)return;if(sizes[a]<sizes[b])swap(a,b);parent[b]=a;sizes[a]+=sizes[b];};
vector<K> pkeys(Qn);for(U i=0;i<Qn;i++)pkeys[i]=packed(qk[i]);
auto enQ=[&](U i,auto fn){K k=qk[i];int e=k>>49;K t=k&BMask;for(int j=0;j<6;j++)if(((e>>j)&3)==1||((e>>j)&3)==2){K v=(K(e^(3<<j))<<49)|t;auto it=qm.find(v);if(it!=qm.end())fn(it->second,j);}};
size_t edges=0;for(U i=0;i<Qn;i++)enQ(i,[&](U j,int b){int e=qk[i]>>49,ep=qk[j]>>49;auto&a=pars[e];auto&ap=pars[ep];
// Exact weighted-row ratio identity and per-edge C phi cancellation.
assert(a.hop[b]*L*a.phi==Z(T[b])*ap.phi*a.den);
assert(ap.hop[b]*L*ap.phi==Z(T[b])*a.phi*ap.den);
if(pkeys[i]<pkeys[j]){unite(i,j);edges++;}
});
vector<K> least(Qn,ULLONG_MAX);for(U i=0;i<Qn;i++){U r=root(i);least[r]=min(least[r],pkeys[i]);}
vector<U> ord(Qn);iota(ord.begin(),ord.end(),0);sort(ord.begin(),ord.end(),[&](U a,U b){K x=least[root(a)],y=least[root(b)];return x!=y?x<y:pkeys[a]<pkeys[b];});
struct Sha{SHA256_CTX c;string buf;Sha(){SHA256_Init(&c);buf.reserve(1<<20);}void add(string s){buf+=s;if(buf.size()>=1<<20){SHA256_Update(&c,buf.data(),buf.size());buf.clear();}}string finish(){SHA256_Update(&c,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&c);string out;const char*d="0123456789abcdef";for(auto x:h){out+=d[x>>4];out+=d[x&15];}return out;}}sha;
array<size_t,36> hist{};size_t components=0,slots=0,edges2=0,maxsize=0;
for(size_t i=0;i<Qn;){size_t j=i+1;U r=root(ord[i]);while(j<Qn&&root(ord[j])==r)j++;size_t m=j-i;assert(m==sizes[r]&&m<=35);hist[m]++;maxsize=max(maxsize,m);components++;slots+=m*(m+1)/2;
 string line="C";for(size_t k=i;k<j;k++)line+=" "+to_string(pkeys[ord[k]]);sha.add(line+"\n");
 for(size_t k=i;k<j;k++){U a=ord[k];vector<pair<K,int>> outgoing;enQ(a,[&](U b,int bond){assert(root(b)==r);if(pkeys[b]>pkeys[a])outgoing.emplace_back(pkeys[b],bond);});sort(outgoing.begin(),outgoing.end());for(auto [key,b]:outgoing){sha.add("E "+to_string(pkeys[a])+" "+to_string(key)+" "+to_string(b)+"\n");edges2++;}}
 i=j;
}
assert(edges==edges2);cout<<"components "<<components<<" edges "<<edges<<" max "<<maxsize<<" slots "<<slots<<" hash "<<sha.finish()<<endl;
cout<<"hist";for(int k=1;k<=35;k++)cout<<" "<<hist[k];cout<<endl;
cout<<"all Qc D_i exact positive >.184; all internal hops verified ratio and Cphi=Dphi by exact Laplacian edge identity; no solver executed"<<endl;
}
int main(){for(int i=0;i<7;i++)p[i]=i?73*p[i-1]:1;ifstream f("input.txt");assert(f>>L);for(auto&x:W)f>>x;for(auto&x:T)f>>x;for(auto&ar:edgePh)for(auto&x:ar)f>>x;for(auto&j:costP)for(auto&o:j)for(auto&x:o)f>>x;
int n,ne;size_t P,Q,pp,pq;assert(f>>n>>P>>Q>>pp>>pq>>ne);assert(n==3);sector(f,n,P,Q,pp,pq,ne);}
