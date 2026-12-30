#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using W=__uint128_t;using T=array<int,16>;
vector<T> ns;vector<int> ranks;vector<I> weights;unordered_map<U,int> lookup;U p[16];I fac[8];
U key(T const& t){U x=0;for(int i=0;i<16;i++)x+=p[i]*t[i];return x;}
void tuples(T& t,int i,int left,int r){if(i==15){t[i]=left;lookup[key(t)]=ns.size();ns.push_back(t);ranks.push_back(r);I w=fac[7];for(int x:t){assert(w%fac[x]==0);w/=fac[x];}weights.push_back(w);return;}for(t[i]=0;t[i]<=left;t[i]++)tuples(t,i+1,left-t[i],r);}
string fmt(X x){if(x<0)return "-"+fmt(-x);if(!x)return "0";string s;while(x){s.push_back('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
int main(){
for(int i=0;i<16;i++)p[i]=i?9*p[i-1]:1;fac[0]=1;for(int i=1;i<8;i++)fac[i]=fac[i-1]*i;
T t{};for(int r=0;r<=7;r++)tuples(t,0,r,r);int n=ns.size(),n6=upper_bound(ranks.begin(),ranks.end(),6)-ranks.begin(),n5=upper_bound(ranks.begin(),ranks.end(),5)-ranks.begin(),n4=upper_bound(ranks.begin(),ranks.end(),4)-ranks.begin();assert(n==245157&&n6==74613&&n5==20349&&n4==4845);
vector<int> masks,canon;array<int,65536> mi{};for(int m=0;m<65536;m++)if(__builtin_popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
vector<T> perms;for(int s:{-1,1})for(int r=0;r<16;r++){T q;for(int i=0;i<16;i++)q[i]=(r+s*i+16)%16;perms.push_back(q);}
vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==440);
size_t N5=(size_t)n5*masks.size();vector<I> q(N5,LLONG_MIN);
ifstream in("/tmp/ap16_center_m5/q5.json");char c;string s;size_t nr=0,assigned=0;I peak=0;
for(int j=0;j<n5;j++){U k=key(ns[j]);array<U,32> keys{};array<int,32> row{};for(int g=0;g<32;g++){for(int i=0;i<16;i++)keys[g]+=p[perms[g][i]]*ns[j][i];row[g]=lookup.at(keys[g]);}
for(int a:canon){bool minimal=true;for(int g=0;g<32;g++)if(pm[a][g]==a&&keys[g]<k)minimal=false;if(!minimal)continue;
while(in.get(c)&&c!='"'){}assert(in&&c=='"');getline(in,s,'"');I v=stoll(s);peak=max(peak,abs(v));nr++;
for(int g=0;g<32;g++){size_t k=(size_t)pm[a][g]*n5+row[g];if(q[k]==LLONG_MIN){q[k]=v;assigned++;}else assert(q[k]==v);}
}}
while(in.get(c))assert(c!='"');assert(nr==8188064&&assigned==N5&&N5==261891630);for(I x:q)assert(x!=LLONG_MIN);
assert(peak>0&&peak<=1000000000000LL);cout<<"census "<<n<<" reps "<<nr<<" expanded "<<assigned<<" peak "<<peak<<endl;


vector<array<int,16>> up(n6),dn(n);vector<vector<pair<int,int>>> downs(n);
vector<U> tk(n);for(int j=0;j<n;j++){U k=tk[j]=key(ns[j]);for(int i=0;i<16;i++){dn[j][i]=ns[j][i]?lookup.at(k-p[i]):-1;if(ns[j][i])downs[j].emplace_back(i,dn[j][i]);if(j<n6)up[j][i]=ranks[j]<6?lookup.at(k+p[i]):-1;}}
vector<vector<int>> hops(masks.size());size_t nh=0;
for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int par=abs(i-j)==15;for(int k=min(i,j)+1;k<max(i,j);k++)par+=m>>k&1;assert(par%2==0);hops[a].push_back(mi[m^(1<<i)^(1<<j)]);nh++;}}}assert(nh==109824);cout<<"signed hops "<<nh<<endl;
vector<vector<int>> stabs;vector<int> cind(masks.size(),-1);for(size_t ii=0;ii<canon.size();ii++){int a=canon[ii];cind[a]=ii;vector<int>s;for(int g=0;g<32;g++)if(pm[a][g]==a)s.push_back(g);stabs.push_back(s);}
vector<vector<int>> torep(masks.size());vector<int> rindex(masks.size());
for(int a=0;a<(int)masks.size();a++){int m=*min_element(pm[a].begin(),pm[a].end());rindex[a]=cind[m];assert(rindex[a]>=0);for(int g=0;g<32;g++)if(pm[a][g]==m)torep[a].push_back(g);}
vector<array<int,32>> tr(n6);
for(int j=0;j<n6;j++)for(int g=0;g<32;g++){U v=0;for(int i=0;i<16;i++)v+=p[perms[g][i]]*ns[j][i];tr[j][g]=lookup.at(v);}
// literal q5; independently gather A q on M6 invariant representative chart,
// dense tuple x canonical electronic-mask table (not author's serialized bank).
size_t C=canon.size();vector<I> aq((size_t)n6*C,LLONG_MIN);
auto qget=[&](int a,int j)->I{return j>=0&&j<n5?q[(size_t)a*n5+j]:0;};
I maxa=0;size_t nfound=0;
for(int j=0;j<n6;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){bool keep=true;for(int g:stabs[ii])if(tk[tr[j][g]]<tk[j]){keep=false;break;}if(!keep)continue;
int a=canon[ii],m=masks[a];I x=qget(a,j),v=(4*r-36)*x;
if(r<=5){for(int b:hops[a])v-=4*qget(b,j);if(r<5)for(int i=0;i<16;i++){int s=(m>>i&1)?-3:3;v+=s*qget(a,up[j][i]);}}
for(auto [i,d]:downs[j]){int s=(m>>i&1)?-3:3;v+=s*ns[j][i]*qget(a,d);}
aq[(size_t)j*C+ii]=v;maxa=max(maxa,abs(v));nfound++;
}}assert(nfound==30018404);assert(maxa<LLONG_MAX/1000&&peak<LLONG_MAX/1000);cout<<"Aq reps "<<nfound<<" peak "<<maxa<<endl;
// Exact compact lookup: min canonical tuple by independent precomputed transform table.
auto get=[&](int a,int j)->I{if(j<0||j>=n6)return 0;int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}I x=aq[(size_t)best*C+rindex[a]];assert(x!=LLONG_MIN);return x;};

// A² q5 exact full-domain gather from independently constructed Aq6.
auto a2=[&](int a,int j)->X{
 int r=ranks[j],m=masks[a];X y=get(a,j),z=(4*r-36)*y;
 if(r<=6){for(int b:hops[a])z-=4*(X)get(b,j);if(r<6)for(int i=0;i<16;i++){int s=(m>>i&1)?-3:3;z+=s*(X)get(a,up[j][i]);}}
 for(auto [i,d]:downs[j]){int s=(m>>i&1)?-3:3;z+=s*(X)ns[j][i]*get(a,d);}
 return z;
};
auto zfmt=[&](X v){return fmt(v);};
auto pz=[&](X v)->mpz_class{return mpz_class(fmt(v));};
auto pzu=[&](W v)->mpz_class{uint64_t p[2]={(uint64_t)v,(uint64_t)(v>>64)};mpz_class z;mpz_import(z.get_mpz_t(),2,-1,8,0,0,p);return z;};
struct Row{U packed;X value;uint64_t w;W score;int a,j;};
auto better=[](const Row& a,const Row& b){return a.score>b.score||(a.score==b.score&&a.packed<b.packed);};
priority_queue<Row,vector<Row>,decltype(better)> heap(better);
mpz_class totalScore=0;size_t nr7=0,ex7=0,nonzero=0;X peakprime=0;
// Independently verify inherited full parent exact maximum (q' all M6 rows).
for(int j=0;j<n6;j++)for(size_t ii=0;ii<C;ii++){I y=aq[(size_t)j*C+ii];if(y==LLONG_MIN)continue;X v=-32204*(X)qget(canon[ii],j)-1086*(X)y;assert(v>LLONG_MIN&&v<LLONG_MAX);peakprime=max(peakprime,v<0?-v:v);}
for(int j=n6;j<n;j++){U key0=tk[j];array<U,32> ks{};for(int g=0;g<32;g++)for(int i=0;i<16;i++)ks[g]+=p[perms[g][i]]*ns[j][i];
 U packedt=0;for(int i=0;i<16;i++)packedt|=(U)ns[j][i]<<(3*i);
 for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){if(ks[g]<key0){keep=false;break;}eq+=(ks[g]==key0);}if(!keep)continue;
 assert(eq>0&&32%eq==0);int w=32/eq;nr7++;ex7+=w;int a=canon[ii];
 X v=-1086*a2(a,j);W abs_v=v<0?-v:v;uint64_t ww=w*weights[j];W sc;assert(!__builtin_mul_overflow(abs_v*abs_v,(W)ww,&sc));
 if(sc){nonzero++;totalScore+=pzu(sc);Row t{((U)masks[a]<<48)|packedt,v,ww,sc,a,j};if(heap.size()<65536)heap.push(t);else if(better(t,heap.top())){heap.pop();heap.push(t);}}
}}
assert(nr7==68596440&&ex7==2194901280ULL&&nonzero==nr7&&heap.size()==65536);
vector<Row> selected;while(!heap.empty()){selected.push_back(heap.top());heap.pop();}sort(selected.begin(),selected.end(),better);
ifstream fs("/tmp/ap16_m6_selected/selection.tsv");string line;getline(fs,line);mpz_class captured=0;
for(auto &r:selected){U k;string v,ww,score;assert(fs>>k>>v>>ww>>score);assert(k==r.packed&&v==fmt(r.value)&&ww==to_string(r.w)&&mpz_class(score)==pzu(r.score));captured+=pzu(r.score);}
assert(!(fs>>line));cout<<"selection "<<nr7<<" "<<ex7<<" "<<nonzero<<" "<<selected.size()<<" "<<fmt(peakprime)<<" "<<totalScore<<" "<<captured<<endl;
// Read sole frozen delta in validated selection order, no numerical fit.
vector<X> delta;ifstream fd("/tmp/ap16_m6_selected/delta.json");char cc;string st;while(fd.get(cc))if(cc=='"'){getline(fd,st,'"');mpz_class zz(st);assert(mpz_sizeinbase(zz.get_mpz_t(),2)<110);X x=0;bool neg=st[0]=='-';for(char c:st)if(c!='-')x=x*10+(c-'0');delta.push_back(neg?-x:x);}assert(delta.size()==selected.size());
// Independent compressed *scatter*: each canonical source contributes its full orbit
// count times transition to canonical target, then divide by target orbit count.
struct Key{U t;int a;bool operator==(Key const& o)const{return t==o.t&&a==o.a;}};
struct Hash{size_t operator()(Key const& k)const{U h=k.t^((U)(k.a+1)*0x9e3779b97f4a7c15ULL);return h^(h>>33);}};
struct Entry{X summed=0,delta=0;};
unordered_map<Key,Entry,Hash> reach;reach.reserve(1500000);
auto canonize=[&](int a,T const&t)->Key{U best=ULLONG_MAX;for(int g:torep[a]){U k=0;for(int i=0;i<16;i++)k+=p[perms[g][i]]*t[i];best=min(best,k);}return {best,canon[rindex[a]]};};
auto decode=[&](U k)->T{T t{};for(int i=0;i<16;i++){t[i]=k%9;k/=9;}assert(!k);return t;};
auto orbit=[&](Key const& k,T const&t)->int{int eq=0;for(int g:stabs[rindex[k.a]]){U z=0;for(int i=0;i<16;i++)z+=p[perms[g][i]]*t[i];eq+=(z==k.t);}assert(eq>0&&32%eq==0);return 32/eq;};
X maxd=0,maxad=0;
for(size_t i=0;i<selected.size();i++){auto&r=selected[i];T t=ns[r.j];int a=r.a,m=masks[a];Key k{tk[r.j],a};int wi=orbit(k,t);auto d=delta[i];reach[k].delta=d;maxd=max(maxd,d<0?-d:d);
 auto put=[&](int aa,T const& tt,X c){Key kk=canonize(aa,tt);reach[kk].summed+=wi*c*d;};
 put(a,t,-8);for(int b:hops[a])put(b,t,-4);
 for(int h=0;h<16;h++){int s=(m>>h&1)?-3:3;T u=t;u[h]++;put(a,u,s*(t[h]+1));if(t[h]){u=t;u[h]--;put(a,u,s);}}
}
array<array<mpz_class,6>,9> corr{};array<size_t,9> rows{},expanded{};uint64_t fac8=40320;
for(auto &kv:reach){auto k=kv.first;auto ent=kv.second;T t=decode(k.t);int r=accumulate(t.begin(),t.end(),0);assert(r>=6&&r<=8);int wi=orbit(k,t);assert(ent.summed%wi==0);X ad=ent.summed/wi;maxad=max(maxad,ad<0?-ad:ad);rows[r]++;expanded[r]+=wi;uint64_t w=fac8;for(int v:t){uint64_t f=1;for(int j=1;j<=v;j++)f*=j;assert(w%f==0);w/=f;}w*=wi;
X qp=0,ap=0;if(r<=7){int j=lookup.at(k.t);qp=-32204*(X)qget(k.a,j)-1086*(X)get(k.a,j);ap=-32204*(X)get(k.a,j)-1086*a2(k.a,j);}
array<mpz_class,6> vals{pz(ent.delta)*pz(ent.delta),pz(ent.delta)*pz(ap),pz(qp)*pz(ad),pz(ent.delta)*pz(ad),pz(ap)*pz(ad),pz(ad)*pz(ad)};
for(int i=0;i<6;i++)corr[r][i]+=vals[i]*w;
}
cout<<"reachable "<<reach.size()<<" maxDelta "<<fmt(maxd)<<" maxAdelta "<<fmt(maxad)<<endl;
array<mpz_class,6> co{};for(int r=6;r<=8;r++){cout<<r<<" "<<rows[r]<<" "<<expanded[r];for(int i=0;i<6;i++){cout<<" "<<corr[r][i];co[i]+=corr[r][i];}cout<<endl;}
cout<<"corrections";for(auto& x:co)cout<<" "<<x;cout<<endl;assert(co[1]==co[2]);
}
