#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/sha.h>
#include <omp.h>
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

// Exact parent N/M/S from independently audited sparse parent receipt (checked separately).
mpz_class N,M,S;ifstream pin("/tmp/ap16_full_rank5/parent-exact.txt");assert(pin>>N>>M>>S);
assert(N>0&&M<0&&S>0);
// Independent compressed source scatter of sole frozen rank7 delta onto rank6 overlap.
vector<X> delta;ifstream fd("/tmp/ap16_m6_selected/delta.json");char cc;string st;while(fd.get(cc))if(cc=='"'){getline(fd,st,'"');X v=0;bool neg=st[0]=='-';for(char ch:st)if(ch!='-')v=v*10+(ch-'0');delta.push_back(neg?-v:v);}assert(delta.size()==65536);
ifstream fs("/tmp/ap16_m6_selected/selection.tsv");string line;getline(fs,line);
unordered_map<size_t,X> ad6;ad6.reserve(100000);
auto ind=[&](int a,int j)->size_t{int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}return (size_t)best*C+rindex[a];};
for(size_t i=0;i<delta.size();i++){U packed;string val,ww,score;assert(fs>>packed>>val>>ww>>score);int a=mi[packed>>48];T t{};for(int h=0;h<16;h++)t[h]=(packed>>(3*h))&7;int j=lookup.at(key(t));assert(ranks[j]==7&&cind[a]>=0);int eq=0;U k=tk[j];for(int g:stabs[cind[a]]){U v=0;for(int h=0;h<16;h++)v+=p[perms[g][h]]*t[h];eq+=(v==k);}assert(eq&&32%eq==0);int wi=32/eq;
int m=masks[a];for(auto [h,d]:downs[j]){int s=(m>>h&1)?-3:3;ad6[ind(a,d)]+=wi*s*delta[i];}
}assert(!(fs>>line));assert(ad6.size()==67936);
for(auto &kv:ad6){int j=kv.first/C,ii=kv.first%C;int eq=0;for(int g:stabs[ii])eq+=(tk[tr[j][g]]==tk[j]);assert(eq&&32%eq==0);int w=32/eq;assert(kv.second%w==0);kv.second/=w;}
cout<<"rank6 delta overlap "<<ad6.size()<<endl;
auto qp=[&](int a,int j)->X{return -32204*(X)qget(a,j)-1086*(X)get(a,j);};
auto ap=[&](int a,int j)->X{return -32204*(X)get(a,j)-1086*a2(a,j);};
struct HashStream{SHA256_CTX ctx;string buf="[";bool first=true;HashStream(){SHA256_Init(&ctx);buf.reserve(1<<20);}void add(X v){if(!first)buf+=',';first=false;buf+='"';buf+=fmt(v);buf+='"';if(buf.size()>=(1<<20)){SHA256_Update(&ctx,buf.data(),buf.size());buf.clear();}}string finish(){buf+=']';SHA256_Update(&ctx,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&ctx);string s;const char* d="0123456789abcdef";for(int i=0;i<32;i++){s+=d[h[i]>>4];s+=d[h[i]&15];}return s;}};
auto toX=[&](mpz_class z)->X{string s=z.get_str();X v=0;bool neg=s[0]=='-';assert(mpz_sizeinbase(z.get_mpz_t(),2)<100);for(char c:s)if(c!='-')v=v*10+(c-'0');return neg?-v:v;};
vector<X> B((size_t)(n5-n4)*C,0);vector<I> qp5((size_t)(n5-n4)*C,0);HashStream bh,ah;I nz=0;X maxb=0,maxab=0;
mpz_class raw=0,errsum=0,wnorm=0,g1gen=0,g2gen=0,h1gen=0;
for(int j=n4;j<n5;j++){for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);
int a=canon[ii];X x=qp(a,j),y=ap(a,j);assert(x>LLONG_MIN&&x<LLONG_MAX);qp5[(size_t)(j-n4)*C+ii]=(I)x;mpz_class xx=pz(x),yy=pz(y),t=N*yy-M*xx,u=t>=0?t:-t,bb=(2*u+N)/(2*N);if(t<0)bb=-bb;
X b=toX(bb);B[(size_t)(j-n4)*C+ii]=b;maxb=max(maxb,b<0?-b:b);nz+=(b!=0);bh.add(b);
mpz_class e=N*bb-t;assert(2*abs(e)<=N);uint64_t w=(32/eq)*weights[j]*8;
raw+=w*t*t;errsum+=w*e*e;wnorm+=w;g1gen+=w*xx*bb;g2gen+=w*bb*bb;h1gen+=w*bb*yy;
}}
assert(nz==6237090);assert(4*errsum<=N*N*wnorm&&raw<=N*N*S-N*M*M);
cout<<"B "<<nz<<" "<<fmt(maxb)<<" "<<bh.finish()<<" "<<raw<<" "<<N*N*S-N*M*M<<" "<<errsum<<" "<<wnorm<<" "<<g1gen<<" "<<g2gen<<" "<<h1gen<<endl;
auto bg=[&](int a,int j)->X{if(j<n4||j>=n5)return 0;size_t k=ind(a,j);return B[k-(size_t)n4*C];};
struct Acc{uint64_t d[3]{};void add(W v,uint64_t w){W l=(W)(uint64_t)v*w,h=(v>>64)*w+(l>>64);W a=(W)d[0]+(uint64_t)l,b=(W)d[1]+(uint64_t)h+(a>>64),c=(W)d[2]+(h>>64)+(b>>64);assert((c>>64)==0);d[0]=a;d[1]=b;d[2]=c;}mpz_class value(){mpz_class a;mpz_import(a.get_mpz_t(),3,-1,8,0,0,d);return a;}};
vector<I> AB5((size_t)(n6-n4)*C);
array<array<Acc,14>,7> sums{};array<size_t,7> counts{},exp{};
int lower=lower_bound(ranks.begin(),ranks.end(),4)-ranks.begin();
for(int j=lower;j<n6;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);
int a=canon[ii],m=masks[a];X x=qp(a,j),b=bg(a,j),ab=(4*r-36)*b,y=ap(a,j);
if(r==5)for(int h:hops[a])ab-=4*bg(h,j);
if(r==4)for(int h=0;h<16;h++){int s=(m>>h&1)?-3:3;ab+=s*bg(a,up[j][h]);}
if(r==6){for(auto [h,d]:downs[j]){int s=(m>>h&1)?-3:3;ab+=s*ns[j][h]*bg(a,d);}auto it=ad6.find((size_t)j*C+ii);if(it!=ad6.end())y+=it->second;}
if(r>=5){assert(ab>LLONG_MIN&&ab<LLONG_MAX);AB5[(size_t)(j-n4)*C+ii]=(I)ab;}maxab=max(maxab,ab<0?-ab:ab);ah.add(ab);counts[r]++;exp[r]+=32/eq;uint64_t w=(32/eq)*weights[j]*8;
auto add=[&](int k,X u,X v){W au=u<0?-u:u,av=v<0?-v:v,pv;assert(!__builtin_mul_overflow(au,av,&pv));sums[r][2*k+((u<0)^(v<0))].add(pv,w);};
add(0,x,b);add(1,b,b);add(2,b,y);add(3,b,ab);add(4,y,ab);add(5,ab,ab);add(6,x,ab);
}}
cout<<"AB "<<fmt(maxab)<<" "<<ah.finish()<<endl;
array<mpz_class,7> co{};for(int r=4;r<=6;r++){cout<<r<<" "<<counts[r]<<" "<<exp[r];for(int i=0;i<7;i++){mpz_class v=sums[r][2*i].value()-sums[r][2*i+1].value();cout<<" "<<v;co[i]+=v;}cout<<endl;}
cout<<"moments";for(auto x:co)cout<<" "<<x;cout<<endl;assert(co[0]==g1gen&&co[1]==g2gen&&co[2]==h1gen&&co[2]==co[6]);

// Parent rank5 result exact reproduction, then release literal q5 and B5 (not needed at rank6+).
vector<I>().swap(q);cout<<"literal q5 released"<<endl;
int n7=n;
vector<array<int,32>> tr7(n7);
for(int j=0;j<n7;j++)for(int g=0;g<32;g++){U v=0;for(int h=0;h<16;h++)v+=p[perms[g][h]]*ns[j][h];tr7[j][g]=lookup.at(v);}
auto ind7=[&](int a,int j)->size_t{int best=-1;for(int g:torep[a]){int d=tr7[j][g];if(best<0||tk[d]<tk[best])best=d;}return (size_t)best*C+rindex[a];};
// Independent complete source-orbit scatter for sparse Aδ7 ranks6,7,8.
struct Key{U t;int a;bool operator==(Key const& o)const{return t==o.t&&a==o.a;}};
struct Hash{size_t operator()(Key const& k)const{U h=k.t^((U)(k.a+1)*0x9e3779b97f4a7c15ULL);return h^(h>>33);}};
unordered_map<Key,X,Hash> reach;reach.reserve(1500000);
unordered_map<size_t,I> d7,ad67;d7.reserve(100000);ad67.reserve(900000);
auto canonize=[&](int a,T const&t)->Key{U best=ULLONG_MAX;for(int g:torep[a]){U k=0;for(int h=0;h<16;h++)k+=p[perms[g][h]]*t[h];best=min(best,k);}return {best,canon[rindex[a]]};};
auto decode=[&](U k)->T{T t{};for(int h=0;h<16;h++){t[h]=k%9;k/=9;}assert(!k);return t;};
auto orbit=[&](Key const& k,T const&t)->int{int eq=0;for(int g:stabs[rindex[k.a]]){U z=0;for(int h=0;h<16;h++)z+=p[perms[g][h]]*t[h];eq+=(z==k.t);}assert(eq>0&&32%eq==0);return 32/eq;};
ifstream fs7("/tmp/ap16_m6_selected/selection.tsv");getline(fs7,line);
for(size_t i=0;i<delta.size();i++){U packed;string val,ww,score;assert(fs7>>packed>>val>>ww>>score);int a=mi[packed>>48];T t{};for(int h=0;h<16;h++)t[h]=(packed>>(3*h))&7;int j=lookup.at(key(t));Key k{tk[j],a};int wi=orbit(k,t),m=masks[a];X d=delta[i];assert(d>LLONG_MIN&&d<LLONG_MAX);d7[(size_t)j*C+cind[a]]=(I)d;
auto put=[&](int aa,T const& tt,X c){reach[canonize(aa,tt)]+=wi*c*d;};
put(a,t,-8);for(int b:hops[a])put(b,t,-4);for(int h=0;h<16;h++){int s=(m>>h&1)?-3:3;T u=t;u[h]++;put(a,u,s*(t[h]+1));if(t[h]){u=t;u[h]--;put(a,u,s);}}
}
array<mpz_class,9> ad2{};array<size_t,9> adcount{},adexp{};vector<pair<Key,I>> ad8;
for(auto& kv:reach){Key k=kv.first;T t=decode(k.t);int r=accumulate(t.begin(),t.end(),0),wi=orbit(k,t);assert(r>=6&&r<=8&&kv.second%wi==0);X d=kv.second/wi;assert(d>LLONG_MIN&&d<LLONG_MAX);adcount[r]++;adexp[r]+=wi;uint64_t w=40320;for(int v:t){uint64_t f=1;for(int h=1;h<=v;h++)f*=h;assert(w%f==0);w/=f;}w*=wi;ad2[r]+=w*pz(d)*pz(d);
if(r==8){if(d)ad8.emplace_back(k,(I)d);}else if(d)ad67[(size_t)lookup.at(k.t)*C+cind[k.a]]=(I)d;
}
for(int r=6;r<=8;r++)cout<<"AD "<<r<<" "<<adcount[r]<<" "<<adexp[r]<<" "<<ad2[r]<<endl;
unordered_map<Key,X,Hash>().swap(reach);
auto sparse=[&](const unordered_map<size_t,I>& m,size_t i)->I{auto it=m.find(i);return it==m.end()?0:it->second;};
// Immutable Q exact moments (derived separately from prior independent B5 and sparse receipts).
mpz_class NQ,MQ,SQ;ifstream qpin("/tmp/ap16_full_rank7/parent-exact.txt");mpz_class skip0,skip1,skip2;assert(qpin>>skip0>>skip1>>skip2>>NQ>>MQ>>SQ);
uint64_t D=65536;int k5=-1177;
vector<I> B7((size_t)(n7-n6)*C,0);HashStream bh7;uint64_t nz7=0,ct7=0,ex7=0;
I maxB7=0;Acc rawZeroAcc;mpz_class rawNon=0,err7=0,w7=0,g1g=0;
Acc g2acc,h1pos,h1neg;
for(int j=n6;j<n7;j++){for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr7[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);size_t key=(size_t)j*C+ii;int a=canon[ii];I dj=sparse(d7,key);X aa=ap(a,j)+sparse(ad67,key),bj;
uint64_t w=(32/eq)*weights[j]*8;W aabs=aa<0?-aa:aa;
if(!dj){bj=aa;rawZeroAcc.add(aabs*aabs,w);}else{mpz_class t=NQ*pz(aa)-MQ*dj,u=t>=0?t:-t,bb=(2*u+NQ)/(2*NQ);if(t<0)bb=-bb;bj=toX(bb);mpz_class er=NQ*bb-t;assert(2*abs(er)<=NQ);rawNon+=w*t*t;err7+=w*er*er;g1g+=mpz_class(w)*D*pz(dj)*bb;}
assert(bj>LLONG_MIN&&bj<LLONG_MAX);I b=(I)bj;B7[(size_t)(j-n6)*C+ii]=b;bh7.add(b);nz7+=(b!=0);ct7++;ex7+=32/eq;maxB7=max(maxB7,abs(b));w7+=w;W ba=abs(b);g2acc.add(ba*ba,w);W v=ba*aabs*D;if((b<0)^(aa<0))h1neg.add(v,w);else h1pos.add(v,w);
}}
mpz_class raw7=D*D*(NQ*NQ*rawZeroAcc.value()+rawNon),g2g=g2acc.value(),h1g=h1pos.value()-h1neg.value();
assert(ct7==68596440&&ex7==2194901280ULL&&4*err7<=NQ*NQ*w7);
cout<<"B7 "<<ct7<<" "<<ex7<<" "<<nz7<<" "<<maxB7<<" "<<bh7.finish()<<" "<<raw7<<" "<<NQ*NQ*SQ-NQ*MQ*MQ<<" "<<err7<<" "<<w7<<" "<<g1g<<" "<<g2g<<" "<<h1g<<endl;
auto bg7=[&](int a,int j)->I{if(j<n6||j>=n7)return 0;return B7[ind7(a,j)-(size_t)n6*C];};
// Complete rank6/7 AB7 and overlap moments; coefficients include immutable AB5 rank6.
array<array<Acc,14>,9> s7{};array<size_t,9> cnt7{},exp7{};X maxAB7=0;
auto add7=[&](int r,int k,X u,X v,uint64_t w){W au=u<0?-u:u,av=v<0?-v:v;auto& acc=s7[r][2*k+((u<0)^(v<0))];if(au<av)swap(au,av);assert(av<=UINT64_MAX);W lo=(W)(uint64_t)au*av,hi=(au>>64)*av;acc.add(lo,w);W l=(W)(uint64_t)hi*w,h=(hi>>64)*w+(l>>64);W b=(W)acc.d[1]+(uint64_t)l,c=(W)acc.d[2]+h+(b>>64);assert((c>>64)==0);acc.d[1]=b;acc.d[2]=c;};
vector<I> AB7((size_t)(n7-n5)*C);
for(int j=n5;j<n7;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr7[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);
size_t key=(size_t)j*C+ii;int a=canon[ii],m=masks[a];X Q0=r==6?D*qp(a,j):D*(X)sparse(d7,key),AQ=D*(ap(a,j)+sparse(ad67,key));if(r==6)AQ+=k5*(X)AB5[(size_t)(j-n4)*C+ii];
I b=r==7?B7[(size_t)(j-n6)*C+ii]:0;X ab=(4*r-36)*(X)b;
if(r==7){for(int h:hops[a])ab-=4*(X)bg7(h,j);}
else{for(int h=0;h<16;h++){int s=(m>>h&1)?-3:3;int upj=lookup.at(tk[j]+p[h]);ab+=s*(X)bg7(a,upj);}}
assert(ab>LLONG_MIN&&ab<LLONG_MAX);AB7[(size_t)(j-n5)*C+ii]=(I)ab;maxAB7=max(maxAB7,ab<0?-ab:ab);cnt7[r]++;exp7[r]+=32/eq;uint64_t w=(32/eq)*weights[j]*8;
add7(r,0,Q0,b,w);add7(r,1,b,b,w);add7(r,2,b,AQ,w);add7(r,3,b,ab,w);add7(r,4,AQ,ab,w);add7(r,5,ab,ab,w);add7(r,6,Q0,ab,w);
}}

// Complete previously independently certified rank6/7 AB7 overlaps; inherited rank8 not rerun.
array<mpz_class,7> tot7{};for(int r=6;r<=7;r++){cout<<"AB7 "<<r<<" "<<cnt7[r]<<" "<<exp7[r];for(int k=0;k<7;k++){mpz_class v=s7[r][2*k].value()-s7[r][2*k+1].value();cout<<" "<<v;tot7[k]+=v;}cout<<endl;}
assert(tot7[0]==g1g&&tot7[1]==g2g&&tot7[2]==h1g);
// Immutable Q2 N/M/S from independently reviewed prior rank7 proof, recomputed separately.
mpz_class N2Q,M2Q,S2Q;ifstream p6("/tmp/ap16_full_rank6/parent-exact.txt");string ln;
for(int i=1;i<=12;i++)getline(p6,ln);assert(p6>>N2Q>>M2Q>>S2Q);
int k7=-947;
auto Q2=[&](int a,int j,size_t ii)->X{int r=ranks[j];if(r==5)return D*(X)qp5[(size_t)(j-n4)*C+ii]+k5*B[(size_t)(j-n4)*C+ii];if(r==6)return D*qp(a,j);assert(r==7);return D*(X)sparse(d7,(size_t)j*C+ii)+k7*(X)B7[(size_t)(j-n6)*C+ii];};
auto AQ2=[&](int a,int j,size_t ii)->X{int r=ranks[j];X v=D*(ap(a,j)+(r>=6?sparse(ad67,(size_t)j*C+ii):0));if(r<=6)v+=k5*(X)AB5[(size_t)(j-n4)*C+ii];if(r>=6)v+=k7*(X)AB7[(size_t)(j-n5)*C+ii];return v;};
vector<I> B6((size_t)(n6-n5)*C,0);HashStream bh6,ah6;uint64_t nz6=0,ct6=0;I maxB6=0;mpz_class raw6=0,err6=0,w6=0,g1_6=0,g2_6=0,h1_6=0,ND=N2Q*D;
for(int j=n5;j<n6;j++){for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr7[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);
int a=canon[ii];X x=Q2(a,j,ii),y=AQ2(a,j,ii);mpz_class xx=pz(x),yy=pz(y),t=N2Q*yy-M2Q*xx,u=t>=0?t:-t,bb=(2*u+ND)/(2*ND);if(t<0)bb=-bb;
X bj=toX(bb);assert(bj>LLONG_MIN&&bj<LLONG_MAX);I b=(I)bj;B6[(size_t)(j-n5)*C+ii]=b;bh6.add(b);nz6+=(b!=0);ct6++;maxB6=max(maxB6,abs(b));
mpz_class er=ND*bb-t;assert(2*abs(er)<=ND);uint64_t w=(32/eq)*weights[j]*8;
raw6+=w*t*t;err6+=w*er*er;w6+=w;g1_6+=w*xx*bb;g2_6+=w*bb*bb;h1_6+=w*bb*yy;
}}
assert(nz6==21830340&&ct6==21830340&&4*err6<=ND*ND*w6);
cout<<"B6 "<<ct6<<" "<<nz6<<" "<<maxB6<<" "<<bh6.finish()<<" "<<raw6<<" "<<N2Q*N2Q*SQ-M2Q*M2Q*N2Q<<" "<<err6<<" "<<w6<<" "<<g1_6<<" "<<g2_6<<" "<<h1_6<<endl;
auto bg6=[&](int a,int j)->I{if(j<n5||j>=n6)return 0;return B6[ind7(a,j)-(size_t)n5*C];};
array<array<Acc,14>,8> s6{};array<size_t,8> count6{},exp6{};X maxAB6=0;
auto add6=[&](int r,int k,X u,X v,uint64_t w){W au=u<0?-u:u,av=v<0?-v:v;auto& acc=s6[r][2*k+((u<0)^(v<0))];if(au<av)swap(au,av);assert(av<=UINT64_MAX);W lo=(W)(uint64_t)au*av,hi=(au>>64)*av;acc.add(lo,w);W l=(W)(uint64_t)hi*w,h=(hi>>64)*w+(l>>64);W b=(W)acc.d[1]+(uint64_t)l,c=(W)acc.d[2]+h+(b>>64);assert((c>>64)==0);acc.d[1]=b;acc.d[2]=c;};
for(int j=n4;j<n7;j++){int r=ranks[j];for(size_t ii=0;ii<C;ii++){int eq=0;bool keep=true;for(int g:stabs[ii]){U k=tk[tr7[j][g]];if(k<tk[j]){keep=false;break;}eq+=(k==tk[j]);}if(!keep)continue;assert(eq&&32%eq==0);
int a=canon[ii],m=masks[a];X x=Q2(a,j,ii),y=AQ2(a,j,ii),b=r==6?B6[(size_t)(j-n5)*C+ii]:0,z=(4*r-36)*b;
if(r==6){for(int h:hops[a])z-=4*(X)bg6(h,j);}
if(r==5){for(int h=0;h<16;h++){int s=(m>>h&1)?-3:3;z+=s*(X)bg6(a,up[j][h]);}}
if(r==7){for(auto [h,d]:downs[j]){int s=(m>>h&1)?-3:3;z+=s*(X)ns[j][h]*bg6(a,d);}}
maxAB6=max(maxAB6,z<0?-z:z);ah6.add(z);count6[r]++;exp6[r]+=32/eq;uint64_t w=(32/eq)*weights[j]*8;
add6(r,0,x,b,w);add6(r,1,b,b,w);add6(r,2,b,y,w);add6(r,3,b,z,w);add6(r,4,y,z,w);add6(r,5,z,z,w);add6(r,6,x,z,w);
}}
cout<<"AB6 "<<fmt(maxAB6)<<" "<<ah6.finish()<<endl;array<mpz_class,7> t6{};for(int r=5;r<=7;r++){cout<<r<<" "<<count6[r]<<" "<<exp6[r];for(int k=0;k<7;k++){mpz_class v=s6[r][2*k].value()-s6[r][2*k+1].value();cout<<" "<<v;t6[k]+=v;}cout<<endl;}
cout<<"rank6moments";for(auto x:t6)cout<<" "<<x;cout<<endl;assert(t6[0]==g1_6&&t6[1]==g2_6&&t6[2]==h1_6&&t6[2]==t6[6]);
}
