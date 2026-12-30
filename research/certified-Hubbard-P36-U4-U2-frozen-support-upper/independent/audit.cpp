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
const string src="/workspace/scratch/11ceae138d77/p36_deeper_ci/";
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
struct Hop{B m;int s;};
array<vector<Hop>,36> moves(B m){array<vector<Hop>,36> out;
 for(int i=0;i<36;i++)if(m>>i&1){B r=m^(B(1)<<i);int s=count(m&((B(1)<<i)-1))%2?-1:1;for(int j=0;j<36;j++)if(!(m>>j&1)){int z=count(r&((B(1)<<j)-1))%2?-s:s;out[diff[i][j]].push_back({r|(B(1)<<j),z});}}return out;}
template<class F> void links(Key k,F f){auto a=moves(k.u),b=moves(k.d);for(int p=1;p<36;p++){int q=((6-p/6)%6)*6+(6-p%6)%6;for(auto u:a[p])for(auto d:b[q])f(Key{u.m,d.m},4*u.s*d.s);}}
vector<Key> keys(string name){ifstream f(src+name+"-masks.tsv");vector<Key>k;Key x;while(f>>x.u>>x.d){physical(x);k.push_back(x);}check(f.eof()&&set<Key>(k.begin(),k.end()).size()==k.size());return k;}
vector<int64_t> coeff(string name,size_t size){ifstream f(src+name+"-q.txt");vector<int64_t> q;int64_t x;while(f>>x){check(abs(x)<=1000000000000LL);q.push_back(x);}check(f.eof()&&q.size()==size);return q;}
vector<Key> freecore(){B base=0;vector<int>zero;for(int i=0;i<36;i++){if(eps[i]<0)base|=B(1)<<i;if(!eps[i])zero.push_back(i);}check(count(base)==13&&kinetic(base)==-28&&zero.size()==10);
 vector<B> ms;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)for(int l=k+1;l<10;l++)for(int m=l+1;m<10;m++)ms.push_back(base|(B(1)<<zero[i])|(B(1)<<zero[j])|(B(1)<<zero[k])|(B(1)<<zero[l])|(B(1)<<zero[m]));
 sort(ms.begin(),ms.end());check(ms.size()==252);vector<Key> v;set<pair<int,int>> sectors;for(B x:ms){sectors.insert(mom(x));for(B y:ms){auto [a,b]=mom(x);auto [c,d]=mom(y);if((a+c)%6==0&&(b+d)%6==0)v.push_back({x,y});}}check(sectors.size()==18&&v.size()==3568);return v;}
using Map=unordered_map<Key,int,Hash>;
Map index(vector<Key>const&k){Map m;for(size_t i=0;i<k.size();i++)check(m.emplace(k[i],i).second);return m;}
pair<I,I> moments(vector<Key>const&k, vector<int64_t>const&q, string name){auto idx=index(k);I N=0,H=0;I Hdir=0;B direct=0,und=0,all=0; size_t maxrow=0;for(size_t i=0;i<k.size();i++){N+=I(q[i])*q[i];H+=I(diag(k[i]))*q[i]*q[i];Hdir+=I(diag(k[i]))*q[i]*q[i];size_t row=1;links(k[i],[&](Key j,int s){all++;auto it=idx.find(j);if(it==idx.end())return;direct++;row++;Hdir+=I(s)*q[i]*q[it->second];if(it->second>int(i)){und++;H+=I(2*s)*q[i]*q[it->second];}});maxrow=max(maxrow,row);}check(direct==2*und&&N>0&&Hdir==H);cout<<name<<" rows "<<k.size()<<" full "<<all<<" directed "<<direct<<" undirected "<<und<<" exterior "<<all-direct<<" maxrow "<<maxrow<<" N "<<dec(N)<<" H36 "<<dec(H)<<endl;return {N,H};}

int main(){init();auto k=keys("deep");check(k.size()==298480);auto core=freecore();check(equal(core.begin(),core.end(),k.begin()));
vector<int64_t>q;ifstream f("../p36_u4_upper/transfer-q.txt");int64_t x;while(f>>x){check(abs(x)<=1000000000000LL);q.push_back(x);}check(f.eof()&&q.size()==k.size());check(*max_element(q.begin(),q.end())==1000000000000LL);
auto [N,H]=moments(k,q,"U4");ofstream out("moments.tsv");out<<dec(N)<<"\t"<<dec(H)<<"\n";}
