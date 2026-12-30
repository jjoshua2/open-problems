#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/evp.h>
using namespace std; using I=__int128_t; using B=uint64_t;
struct Key {B u,d; auto operator<=>(const Key&)const=default;};
struct Rec{Key k;int64_t r;};
struct Rank{Key k; int64_t r; I den;};
void check(bool c){if(!c) throw runtime_error("check failed");}
string dec(I x){if(!x)return "0"; bool n=x<0; if(n)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(n)s+='-';reverse(s.begin(),s.end());return s;}
B mix(B x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
B bucket(Key k){return (mix(k.u)^rotl(mix(k.d),23))&63;}
struct Hash{size_t operator()(Key k)const{return k.u*0x9e3779b97f4a7c15ULL+rotl(k.d,31);}};
const string src="../p36_u4_lowkin/";
int eps[36],diff[36][36]; int count(B x){return popcount(x);}
int kinetic(B m){int z=0;while(m){int a=countr_zero(m);m&=m-1;z+=eps[a];}return z;}
pair<int,int> mom(B m){int x=0,y=0;while(m){int a=countr_zero(m);m&=m-1;x+=a/6;y+=a%6;}return {x%6,y%6};}
void physical(Key k){check((k.u>>36)==0&&(k.d>>36)==0&&count(k.u)==18&&count(k.d)==18);auto [x,y]=mom(k.u);auto [z,w]=mom(k.d);check((x+z)%6==0&&(y+w)%6==0);}
int diag(Key k){return 36*(kinetic(k.u)+kinetic(k.d))+1296;}
void init(){
 // ζ^0 ... ζ^5 in Q[ζ]/(ζ²−ζ+1); Fourier sum and nearest neighbor hopping.
 int a[]={1,0,-1,-1,0,1}; // corrected below: ζ=(0,1), ζ^2=(-1,1), ζ^3=(-1,0), ζ^4=(0,-1), ζ^5=(1,-1)
 int b[]={0,1,1,0,-1,-1};
 for(int p=0;p<6;p++){int x=0,y=0;for(int j=0;j<6;j++){x+=a[j*p%6];y+=b[j*p%6];}check(x==(p==0?6:0)&&y==0);}
 int hist[9]={};
 for(int k=0;k<36;k++){int x=k/6,y=k%6;eps[k]=-a[x]-a[(6-x)%6]-a[y]-a[(6-y)%6];check(b[x]+b[(6-x)%6]+b[y]+b[(6-y)%6]==0);hist[eps[k]+4]++;
 for(int l=0;l<36;l++)diff[k][l]=(((l/6-k/6)+6)%6)*6+((l%6-k%6+6)%6);}
 int h[]={1,4,4,4,10,4,4,4,1};check(equal(hist,hist+9,h));cout<<"Fourier exact and kinetic shell PASS\n";
}
struct Hop {B m;int s,K;};
struct Batch {array<array<Hop,18>,36> row;array<int,36> len{};};
template<bool withK> Batch moves(B m){Batch a;for(B u=m;u;u&=u-1){int i=countr_zero(u);B r=m^(B(1)<<i);int s=count(m&((B(1)<<i)-1))%2?-1:1;
for(B v=(~m)&((B(1)<<36)-1);v;v&=v-1){int j=countr_zero(v),p=diff[i][j],z=count(r&((B(1)<<j)-1))%2?-s:s;assert(a.len[p]<18);B x=r|(B(1)<<j);a.row[p][a.len[p]++]={x,z,withK?kinetic(x):0};}}return a;}
template<class F> B links(Key k,F f){constexpr bool withK=is_invocable_v<F,Key,int,int>;auto a=moves<withK>(k.u),b=moves<withK>(k.d);B n=0;for(int p=1;p<36;p++){int q=((6-p/6)%6)*6+(6-p%6)%6;n+=a.len[p]*b.len[q];for(int i=0;i<a.len[p];i++)for(int j=0;j<b.len[q];j++){auto u=a.row[p][i],d=b.row[q][j];if constexpr(withK)f(Key{u.m,d.m},4*u.s*d.s,u.K+d.K);else f(Key{u.m,d.m},4*u.s*d.s);}}assert(n<=35*18*18);return n;}
vector<Key> keys(string name){ifstream f(src+name+"-masks.tsv");vector<Key>k;Key x;while(f>>x.u>>x.d){physical(x);k.push_back(x);}check(f.eof()&&set<Key>(k.begin(),k.end()).size()==k.size());return k;}
vector<int64_t> coeff(string name,size_t size){ifstream f(src+name+"-q.txt");vector<int64_t> q;int64_t x;while(f>>x){check(abs(x)<=1000000000000LL);q.push_back(x);}check(f.eof()&&q.size()==size);return q;}
vector<Key> freecore(){B base=0;vector<int>zero;for(int i=0;i<36;i++){if(eps[i]<0)base|=B(1)<<i;if(!eps[i])zero.push_back(i);}check(count(base)==13&&kinetic(base)==-28&&zero.size()==10);
 vector<B> ms;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)for(int l=k+1;l<10;l++)for(int m=l+1;m<10;m++)ms.push_back(base|(B(1)<<zero[i])|(B(1)<<zero[j])|(B(1)<<zero[k])|(B(1)<<zero[l])|(B(1)<<zero[m]));
 sort(ms.begin(),ms.end());check(ms.size()==252);vector<Key> v;set<pair<int,int>> sectors;for(B x:ms){sectors.insert(mom(x));for(B y:ms){auto [a,b]=mom(x);auto [c,d]=mom(y);if((a+c)%6==0&&(b+d)%6==0)v.push_back({x,y});}}check(sectors.size()==18&&v.size()==3568);return v;}
using Map=unordered_map<Key,int,Hash>;
Map index(vector<Key>const&k){Map m;for(size_t i=0;i<k.size();i++)check(m.emplace(k[i],i).second);return m;}
pair<I,I> moments(vector<Key>const&k, vector<int64_t>const&q, string name){auto idx=index(k);I N=0,H=0;B direct=0,und=0,all=0;for(size_t i=0;i<k.size();i++){N+=I(q[i])*q[i];H+=I(diag(k[i]))*q[i]*q[i];links(k[i],[&](Key j,int s){all++;auto it=idx.find(j);if(it==idx.end())return;direct++;if(it->second>int(i)){und++;H+=I(2*s)*q[i]*q[it->second];}});}check(direct==2*und&&N>0);cout<<name<<" rows "<<k.size()<<" full "<<all<<" directed "<<direct<<" undirected "<<und<<" N "<<dec(N)<<" H36 "<<dec(H)<<endl;return {N,H};}
using U=__uint128_t;
constexpr B ALL=(1ULL<<36)-1;constexpr U MASK=(U(1)<<43)-1;constexpr I OFFSET=I(1)<<42;
constexpr size_t KEEP=1048576,BASE=298480;
int64_t abs64(int64_t n){assert(n!=INT64_MIN);return n<0?-n:n;}
I parse(string s){I n=0;for(size_t i=s[0]=='-';i<s.size();i++){assert(isdigit(s[i])&&n<(I(1)<<120)/10);n=n*10+(s[i]-'0');}return s[0]=='-'?-n:n;}
mpz_class wide(I x){return mpz_class(dec(x));}
struct Sha {EVP_MD_CTX* c;vector<B> pending;Sha(){c=EVP_MD_CTX_new();check(c&&EVP_DigestInit_ex(c,EVP_sha256(),nullptr));pending.reserve(131072);}void add(Key k,int64_t r){pending.push_back(k.u);pending.push_back(k.d);pending.push_back(B(r));if(pending.size()>120000){check(EVP_DigestUpdate(c,pending.data(),pending.size()*8));pending.clear();}}void raw(void const*p,size_t n){check(EVP_DigestUpdate(c,p,n));}
string end(){if(pending.size())check(EVP_DigestUpdate(c,pending.data(),pending.size()*8));unsigned l;unsigned char b[32];check(EVP_DigestFinal_ex(c,b,&l)&&l==32);EVP_MD_CTX_free(c);ostringstream o;for(auto v:b)o<<hex<<setw(2)<<setfill('0')<<int(v);return o.str();}};
B part(Key k){return (mix(k.u)^rotl(mix(k.d),23))&3;}
U encode(Key k,int64_t r){assert(k.u<=ALL&&k.d<=ALL&&r&&abs64(r)<=4000000000000LL);U v=(U(k.u)<<79)+(U(k.d)<<43)+U(I(r)+OFFSET);assert(v>>115==0&&B(v>>79)==k.u&&B((v>>43)&ALL)==k.d&&I(v&MASK)-OFFSET==r);return v;}
Key decode(U a){assert(a>>115==0);return {B(a>>79),B((a>>43)&ALL)};}
int64_t term(U a){I r=I(a&MASK)-OFFSET;assert(r&&r>=-4000000000000LL&&r<=4000000000000LL);return int64_t(r);}
int compare(Rank a,Rank b){mpz_class l=wide(I(a.r)*a.r)*wide(b.den),r=wide(I(b.r)*b.r)*wide(a.den);return l>r?-1:l<r?1:a.k<b.k?-1:a.k>b.k?1:0;}
struct Cut {I den;int64_t floorroot;bool equal;};
array<Cut,113> threshold(I N,I H,Rank cut){array<Cut,113> c;
for(int K=-56;K<=56;K++){auto& a=c[K+56];a.den=I(36*K+1296)*N-H;assert(a.den>0);mpz_class m=wide(I(cut.r)*cut.r)*wide(a.den),d=wide(cut.den),q,z;
mpz_fdiv_q(q.get_mpz_t(),m.get_mpz_t(),d.get_mpz_t());mpz_sqrt(z.get_mpz_t(),q.get_mpz_t());assert(z*z*d<=m&&(z+1)*(z+1)*d>m&&z.fits_slong_p());a.floorroot=z.get_si();a.equal=z*z*d==m;}
return c;}
vector<Rank> ranked(I N,I H){ifstream f(src+"ranked.tsv");size_t i;Rank a;string den,flag;vector<Rank> r;r.reserve(KEEP+1);while(f>>i>>a.k.u>>a.k.d>>a.r>>den>>flag){physical(a.k);assert(i==r.size()&&a.r!=0&&flag==(i<KEEP?"keep":"first_excluded"));a.den=parse(den);assert(a.den==I(diag(a.k))*N-H&&a.den>0);if(i)assert(compare(r.back(),a)<0);r.push_back(a);}assert(f.eof()&&r.size()==KEEP+1);return r;}
void select(vector<Key>const&k,vector<int64_t>const&q,I N,I H,vector<Rank> const&r){
auto cut=r.back();auto c=threshold(N,H,cut);unordered_set<Key,Hash> inside;inside.reserve(BASE*2);for(Key x:k)assert(inside.insert(x).second);
unordered_map<Key,size_t,Hash> want;want.reserve(r.size()*2);for(size_t j=0;j<r.size();j++)assert(want.emplace(r[j].k,j).second);
vector<bool> seen(r.size());B allkeys=0,allnz=0,allraw=0,allin=0,allex=0;I sum=0;ofstream out("partitions.tsv");
ifstream expected(src+"partitions.tsv");string header;getline(expected,header);out<<header<<"\n";
for(int b=0;b<4;b++){auto start=chrono::steady_clock::now();vector<U> p;p.reserve(60000000);
B raw=0,in=0,ex=0;for(size_t i=0;i<k.size();i++){raw+=links(k[i],[&](Key t,int v,int K){if(part(t)!=B(b))return;if(inside.contains(t)){in++;return;}assert(K>=-56);if(K> -50){ex++;return;}assert(p.size()<60000000);p.push_back(encode(t,v*q[i]));});}
assert(raw==949854514);Sha sha;static_assert(endian::native==endian::little);sha.raw(p.data(),p.size()*sizeof(U));auto rawsha=sha.end();sort(p.begin(),p.end());
B unique=0,nz=0;I s2=0;Sha agg;for(size_t i=0;i<p.size();){Key t=decode(p[i]);physical(t);assert(part(t)==B(b)&&kinetic(t.u)+kinetic(t.d)<=-50);I sr=0;size_t j=i;while(j<p.size()&&p[j]>>43==p[i]>>43){sr+=term(p[j++]);}assert(sr>=-I(BASE)*4000000000000LL&&sr<=I(BASE)*4000000000000LL&&j-i<=BASE);
int64_t v=sr;agg.add(t,v);unique++;if(v){nz++;I sq=I(v)*v;assert(s2<=I((U(1)<<127)-1)-sq);s2+=sq;int z=kinetic(t.u)+kinetic(t.d)+56;assert(z>=0&&z<=112);auto a=c[z];auto av=abs64(v);bool top=av>a.floorroot||(av==a.floorroot&&a.equal&&t<=cut.k);if(top){auto it=want.find(t);assert(it!=want.end());size_t x=it->second;assert(!seen[x]&&r[x].r==v&&r[x].den==a.den);seen[x]=true;}}
i=j;}
auto aggsha=agg.end();ostringstream row;row<<b<<"\t"<<raw<<"\t"<<in<<"\t"<<ex<<"\t"<<p.size()<<"\t"<<unique<<"\t"<<nz<<"\t"<<dec(s2)<<"\t"<<rawsha<<"\t"<<aggsha;string prior;getline(expected,prior);assert(prior==row.str());out<<row.str()<<"\n";out.flush();allkeys+=unique;allnz+=nz;allraw+=p.size();allin+=in;allex+=ex;sum+=s2;
cout<<"partition "<<b<<" matched full canonical receipt, seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" selected seen "<<count(seen.begin(),seen.end(),true)<<endl;}
assert(allraw==77114679&&allin==15919034&&allex==856820801&&allkeys==20563582&&allnz==20563582&&count(seen.begin(),seen.end(),true)==KEEP+1);
cout<<"SELECT PASS "<<allraw<<" "<<allin<<" "<<allex<<" "<<allkeys<<" "<<allnz<<" r2 "<<dec(sum)<<" full threshold exact keys "<<KEEP+1<<endl;}
struct Dir{Key k;int g;int64_t p;};
int64_t shellround(int64_t r,int64_t m){assert(m>0);I a=-I(r)*1000000000000LL;bool neg=a<0;if(neg)a=-a;I v=a/m,rem=a%m;if(2*rem>=m)v++;assert(v<=1000000000000LL);return neg?-int64_t(v):int64_t(v);}
void project(vector<Key>const&k,vector<int64_t>const&q,I N,I H,vector<Rank>const&r){
map<pair<int,int>,int64_t> peak;map<pair<int,int>,int> groups;
auto pairkey=[](Key x){int a=kinetic(x.u),b=kinetic(x.d);assert(a>=-28&&b>=-28&&a+b<=-50);return make_pair(min(a,b),max(a,b));};
for(size_t i=0;i<KEEP;i++){auto a=r[i];auto n=pairkey(a.k);peak[n]=max(peak[n],abs64(a.r));}
int G=1;for(auto [k,v]:peak){assert(v>0);groups[k]=G++;}assert(G==15);
vector<Dir> d;d.reserve(BASE+KEEP);for(size_t i=0;i<BASE;i++)d.push_back({k[i],0,q[i]});
for(size_t i=0;i<KEEP;i++){auto a=r[i];auto n=pairkey(a.k);d.push_back({a.k,groups.at(n),shellround(a.r,peak.at(n))});}
unordered_map<Key,int,Hash> idx;idx.reserve(d.size()*2);
vector<I> norm(G),T(G*G),V(G*G);vector<B> counts(G);vector<int64_t> maxp(G);
ifstream fd(src+"directions.tsv");for(size_t i=0;i<d.size();i++){auto a=d[i];Key x;int g;int64_t p;assert(fd>>x.u>>x.d>>g>>p&&x==a.k&&g==a.g&&p==a.p);assert(idx.emplace(a.k,i).second);norm[g]+=I(p)*p;counts[g]++;maxp[g]=max(maxp[g],abs64(p));}string extra;assert(!(fd>>extra));
ifstream fg(src+"groups.tsv");string l;getline(fg,l);
auto groupcheck=[&](int g,string kin,int64_t rm){size_t n;int j;int64_t x,m;string kk,s;assert(fg>>j>>kk>>x>>n>>m>>s&&j==g&&kk==kin&&x==rm&&n==counts[g]&&m==maxp[g]&&parse(s)==norm[g]);};groupcheck(0,"parent",0);for(auto [k,g]:groups)groupcheck(g,to_string(k.first)+","+to_string(k.second),peak.at(k));assert(!(fg>>extra));
B raw=0,inside=0,maxrow=0;for(size_t i=0;i<d.size();i++){auto a=d[i];I z=I(diag(a.k))*a.p*a.p;T[a.g*G+a.g]+=z;V[a.g*G+a.g]+=z;B n=0;raw+=links(a.k,[&](Key t,int v){auto f=idx.find(t);if(f==idx.end())return;size_t j=f->second;auto b=d[j];I x=I(v)*a.p*b.p;T[a.g*G+b.g]+=x;if(j>i){V[a.g*G+b.g]+=x;V[b.g*G+a.g]+=x;}n++;});inside+=n;maxrow=max(maxrow,n);if(i%131072==131071)cout<<"project rows "<<i+1<<" raw "<<raw<<" inside "<<inside<<endl;}
assert(raw==4283755772ULL&&inside==87824164&&maxrow==1998&&T==V&&norm[0]==N&&T[0]==H);
ifstream fn(src+"projected-N.tsv"),ft(src+"projected-T.tsv");ofstream on("projected-N.tsv"),ot("projected-T.tsv");for(int i=0;i<G;i++){string n;assert(fn>>n&&parse(n)==norm[i]);on<<dec(norm[i])<<"\n";for(int j=0;j<G;j++){string v;assert(ft>>v&&parse(v)==T[i*G+j]&&T[i*G+j]==T[j*G+i]);ot<<(j?"\t":"")<<dec(T[i*G+j]);}ot<<"\n";}assert(!(fn>>extra)&&!(ft>>extra));
cout<<"PROJECT PASS full "<<raw<<" retained "<<inside<<" exterior "<<raw-inside<<" maxrow "<<maxrow<<" groups "<<G<<" all directed and undirected identical"<<endl;}
int main(){init();auto k=keys("parent");auto q=coeff("parent",k.size());assert(k.size()==BASE&&all_of(q.begin(),q.end(),[](auto x){return x!=0;}));auto [N,H]=moments(k,q,"parent");assert(dec(N)=="394088392009113876764426589"&&dec(H)=="-378053260676484332109954601764");auto r=ranked(N,H);select(k,q,N,H,r);project(k,q,N,H,r);}
