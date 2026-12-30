#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <vector>
#include <string>
#include <chrono>
#include <sys/resource.h>
using std::uint64_t;using std::int64_t;using I=__int128_t;
constexpr int D=12870,G=64,N=2591844;
const int64_t EMPTY=std::numeric_limits<int64_t>::min();
auto start=std::chrono::steady_clock::now();
double sec(){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
long rss(){rusage x;getrusage(RUSAGE_SELF,&x);return x.ru_maxrss;}
void ck(bool b,const char*msg){if(!b){std::cerr<<"FAIL "<<msg<<" time "<<sec()<<" rss "<<rss()<<"\n";std::exit(1);}}
int pop(int m){return __builtin_popcount((unsigned)m);}
int sg(int k){return (k&1)?-1:1;}
std::string fmt(I x){if(x==0)return"0";bool sign=x<0;if(sign)x=-x;std::string s;while(x){s.push_back('0'+x%10);x/=10;}if(sign)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
struct M{std::array<int,16> p,s;};
M mul(const M&A,const M&B){M C;for(int i=0;i<16;i++){C.p[i]=A.p[B.p[i]];C.s[i]=B.s[i]*A.s[B.p[i]];}return C;}
M id(){M a;for(int i=0;i<16;i++){a.p[i]=i;a.s[i]=1;}return a;}
M pow(M A,int k){M B=id();while(k--)B=mul(A,B);return B;}
int pos(int x,int y){return (x%4)+4*(y%4);}
M gen(int j){M a;for(int i=0;i<16;i++){int x=i%4,y=i/4;a.s[i]=1;if(j==0)x++;if(j==1){if(y==3)a.s[i]=-1;y++;}if(j==2)x=3-x;if(j==3)y=3-y;a.p[i]=pos(x,y);}return a;}
struct Hop{int dest,sign;};
struct R{int a,b,w;};
int main(){
 std::vector<int64_t> q(N);std::ifstream f("/tmp/pa16_u8_ground/q.bin",std::ios::binary);f.read((char*)q.data(),q.size()*sizeof(q[0]));ck(f&&f.peek()==EOF,"q bytes");
 int64_t maxq=0;for(auto v:q){ck(v>=-1000000000000LL&&v<=1000000000000LL,"q magnitude");maxq=std::max(maxq,(int64_t)std::llabs(v));}
 std::vector<int> masks,idx(65536,-1);
 for(int m=0;m<65536;m++)if(pop(m)==8){idx[m]=masks.size();masks.push_back(m);}
 ck(masks.size()==D,"species masks");
 std::vector<int> ph(D),comp(D);
 for(int a=0;a<D;a++){int parity=0;for(int i=0;i<16;i++)if(masks[a]>>i&1)parity+=i+i%4+i/4;ph[a]=sg(parity);comp[a]=idx[65535^masks[a]];}
 std::map<std::pair<int,int>,int> bonds;
 for(int i=0;i<16;i++)for(int axis=0;axis<2;axis++){int x=i%4,y=i/4;int j=pos(x+(axis==0),y+(axis==1));auto k=std::minmax(i,j);ck(bonds.emplace(k,axis==1&&y==3?1:-1).second,"bond repeat");}
 ck(bonds.size()==32,"bonds");
 std::vector<std::vector<Hop>> hops(D);
 uint64_t nt=0;for(int a=0;a<D;a++)for(auto [edge,t]:bonds){auto [i,j]=edge;int m=masks[a];if((((m>>i)^(m>>j))&1)==0)continue;
  int mid=((1<<j)-1)^((1<<(i+1))-1);
  int c=idx[m^(1<<i)^(1<<j)];ck(c>=0,"CAR mask");hops[a].push_back({c,t*sg(pop(m&mid))});nt++;
 }
 ck(nt==219648,"hops");
 for(int a=0;a<D;a++)for(auto h:hops[a]){
  bool rev=false,phok=false;
  for(auto z:hops[h.dest])if(z.dest==a&&z.sign==h.sign)rev=true;
  for(auto z:hops[comp[a]])if(z.dest==comp[h.dest]&&z.sign==h.sign*ph[a]*ph[h.dest])phok=true;
  ck(rev&&phok,"hopping PH exact");
 }
 std::vector<M> gr;
 for(int a=0;a<4;a++)for(int r=0;r<2;r++)for(int b=0;b<4;b++)for(int s=0;s<2;s++)gr.push_back(mul(mul(pow(gen(0),a),pow(gen(2),r)),mul(pow(gen(1),b),pow(gen(3),s))));
 ck(gr.size()==64,"group");
 std::vector<std::vector<int>> v(G,std::vector<int>(D)),sign(G,std::vector<int>(D));
 for(int g=0;g<G;g++){
  auto A=gr[g];for(auto [k,t]:bonds){auto e=std::minmax(A.p[k.first],A.p[k.second]);ck(bonds.at(e)==t*A.s[k.first]*A.s[k.second],"group bond");}
  for(int a=0;a<D;a++){
   int transformed=0,par=0;for(int i=0;i<16;i++)if(masks[a]>>i&1){
    int p=A.p[i];transformed|=1<<p;par+=A.s[i]<0;
    for(int j=i+1;j<16;j++)if((masks[a]>>j&1)&&p>A.p[j])par++;
   }
   v[g][a]=idx[transformed];sign[g][a]=sg(par);
   ck(v[g][a]>=0,"wedge");
  }
 }
 for(int g=0;g<G;g++)for(int a=0;a<D;a++)ck(v[g][comp[a]]==comp[v[g][a]]&&sign[g][a]*ph[v[g][a]]==sign[g][comp[a]]*ph[a],"PH group");
 std::vector<int> up;
 for(int a=0;a<D;a++){int b=a;for(int g=0;g<G;g++)b=std::min(b,v[g][a]);if(b==a)up.push_back(a);}
 ck(up.size()==283,"up reps");
 // Explicit physical spin-coordinate matrix. No author two-stage lookup,
 // no canonicalization in H application. Sentinel detects overlaps and complete cover.
 std::vector<int64_t> dense((size_t)D*D,EMPTY);
 ck(rss()<3L*1024*1024,"memory");
 std::vector<R> rows;rows.reserve(N);
 uint64_t allowed=0,forbidden=0,unsigneds=0,newwrites=0;
 for(int a:up){
  std::vector<int> st;for(int g=0;g<G;g++)if(v[g][a]==a)st.push_back(g);
  for(int b=0;b<D;b++){
   int minimum=b;bool bad=false;
   for(int g:st){minimum=std::min(minimum,v[g][b]);if(v[g][b]==b&&sign[g][a]*sign[g][b]<0)bad=true;}
   if(minimum!=b)continue;
   unsigneds++;
   int64_t val=bad?0:q.at(rows.size());int cover=0;
   for(int g=0;g<G;g++){
    int aa=v[g][a],bb=v[g][b];int bp=comp[bb];
    int64_t z=val*sign[g][a]*sign[g][b]*ph[bb];
    int64_t& old=dense[(size_t)aa*D+bp];
    if(old==EMPTY){old=z;cover++;}else ck(old==z,"orbit sign duplicate");
   }
   // Each unsigned orbit distinct, hence all group images first introduced here.
   int stabilizer=0;for(int g:st)if(v[g][b]==b)stabilizer++;
   ck(cover*stabilizer==G,"orbit cover size");
   newwrites+=cover;
   if(bad)forbidden+=cover;
   else{allowed+=cover;rows.push_back({a,b,cover});}
  }
 }
 ck(rows.size()==N&&unsigneds==2617648&&allowed==164825636&&forbidden==811264&&newwrites==(uint64_t)D*D,"orbit counts");
 for(auto x:dense)ck(x!=EMPTY,"full dense cover");
 std::cout<<"EXPANDED physical all "<<newwrites<<" allowed "<<allowed<<" forbidden "<<forbidden<<" rows "<<rows.size()<<" maxq "<<maxq<<" elapsed "<<sec()<<" rss "<<rss()<<std::endl;
 I Nrm=0,H=0,H2=0;uint64_t visit=0,nz=0;
 // Direct repulsive physical H, not attractive affine formula.
 auto at=[&](int a,int b){return dense[(size_t)a*D+b];};
 for(size_t k=0;k<rows.size();k++){
  auto row=rows[k];int a=row.a,b=comp[row.b];int64_t x=at(a,b);
  ck(x==q[k]*ph[row.b],"q ordering physical");
  int64_t y=8LL*pop(masks[a]&masks[b])*x;
  for(auto h:hops[a]){y+=h.sign*at(h.dest,b);visit++;}
  for(auto h:hops[b]){y+=h.sign*at(a,h.dest);visit++;}
  ck(std::llabs(y)<=128000000000000LL,"Hq bound");
  Nrm+=(I)row.w*x*x;H+=(I)row.w*x*y;H2+=(I)row.w*y*y;nz+=(x!=0);
 }
 ck(visit==88473600,"visits");
 std::cout<<"EXACT "<<fmt(Nrm)<<" "<<fmt(H)<<" "<<fmt(H2)<<" nnz "<<nz<<" visits "<<visit<<" elapsed "<<sec()<<" rss "<<rss()<<std::endl;
 ck(rss()<3L*1024*1024,"final memory");
}
