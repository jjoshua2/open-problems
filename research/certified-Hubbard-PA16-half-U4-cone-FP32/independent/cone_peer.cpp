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
#include <gmpxx.h>
#include <numeric>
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
 std::vector<int64_t> q(N);std::ifstream f("/tmp/pa16_u4_cone/C.bin",std::ios::binary);f.read((char*)q.data(),q.size()*sizeof(q[0]));ck(f&&f.peek()==EOF,"q bytes");
 int64_t maxq=0;for(auto v:q){ck(v>-(1LL<<51)&&v<(1LL<<51),"q magnitude");maxq=std::max(maxq,(int64_t)std::llabs(v));}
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
 std::vector<M> gr;std::vector<std::array<int,4>> keys;
 for(int a=0;a<4;a++)for(int r=0;r<2;r++)for(int b=0;b<4;b++)for(int s=0;s<2;s++){gr.push_back(mul(mul(pow(gen(0),a),pow(gen(2),r)),mul(pow(gen(1),b),pow(gen(3),s))));keys.push_back({a,r,b,s});}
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
 // Explicit attractive coefficient matrix. No author two-stage lookup,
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
    int aa=v[g][a],bb=v[g][b];int bp=bb;
    int64_t z=val*sign[g][a]*sign[g][b];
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
 std::cout<<"EXPANDED C all "<<newwrites<<" allowed "<<allowed<<" forbidden "<<forbidden<<" rows "<<rows.size()<<" maxq "<<maxq<<" elapsed "<<sec()<<" rss "<<rss()<<std::endl;
 // Exact whole matrix transpose, not just chosen independent blocks.
 for(int a=0;a<D;a++)for(int b=0;b<a;b++)ck(dense[(size_t)a*D+b]==dense[(size_t)b*D+a],"C transpose");
 ck(maxq>0,"C nonzero");
 auto at=[&](int a,int b){return dense[(size_t)a*D+b];};
 auto asmpz=[](I x){bool neg=x<0;unsigned __int128 u=neg?(unsigned __int128)(-x):(unsigned __int128)x;uint64_t z[2]={uint64_t(u),uint64_t(u>>64)};mpz_class a;mpz_import(a.get_mpz_t(),2,-1,8,0,0,z);return neg?-a:a;};
 // Direct original attractive operator on explicit matrix; residual against I.
 const int64_t ell=-46593499020956LL,den=1000000000000LL,grid=1<<24;
 mpz_class sq=0;I maxr=0;uint64_t visits=0;
 for(int k=0;k<N;k++){
  auto row=rows[k];int a=row.a,b=row.b;
  int64_t x=at(a,b);ck(x==q[k],"C ordering");
  I y=-(4LL*pop(masks[a]&masks[b]))*(I)x;
  for(auto h:hops[a]){y+=h.sign*(I)at(h.dest,b);visits++;}
  for(auto h:hops[b]){y+=h.sign*(I)at(a,h.dest);visits++;}
  ck(y>-(I(1)<<58)&&y<(I(1)<<58),"Aq bound");
  I rr=y*den-I(ell)*x-(a==b?I(den)*grid:0);
  I ar=rr<0?-rr:rr;ck(ar<(I(1)<<110),"residual bound");
  maxr=std::max(maxr,ar);
  mpz_class z=asmpz(rr);sq+=row.w*z*z;
 }
 mpz_class threshold=asmpz(I(den)*grid);threshold*=threshold;
 ck(visits==88473600&&sq<threshold,"full R residual");
 std::cout<<"EXACT_R "<<sq<<" threshold "<<threshold<<" max "<<fmt(maxr)<<" visits "<<visits<<" elapsed "<<sec()<<" rss "<<rss()<<std::endl;
 // Exact factor proof: independently assemble (CW)_selected from dense C and explicit signed W columns.
 // Each W column = d sum_g rho(g^{-1})11 D(g)e_j, and W=64 P11.
 auto ch11=[](int k,int a,int r){if(k==4){int t[]={1,0,-1,0};return t[a];}return sg((k/2)*a+(k%2)*r);};
 std::ifstream bs("/tmp/pa16_u4_cone/blocks.txt");ck(bool(bs),"block input");
 int mm[5][5]={{246,192,216,216,408},{184,200,192,192,392},{208,192,200,200,392},{216,200,208,208,408},{400,400,400,400,800}};
 uint64_t totalterms=0,totdim=0;I worstRatioNum=0;
 auto absI=[](I a){return a<0?-a:a;};
 const I reserve=I(1)<<70;
 for(int i=0;i<5;i++)for(int j=0;j<5;j++){
  int ii,jj,n;bs>>ii>>jj>>n;ck(ii==i&&jj==j&&n==mm[i][j],"block id");
  std::vector<int> selected(n);for(int&x:selected){bs>>x;ck(x>=0&&x<D,"basis index");}ck(bool(bs),"basis read");
  int dim=(i==4?2:1)*(j==4?2:1);totdim+=dim*n;
  std::vector<std::vector<std::pair<int,int>>> cols(n);
  // Explicit signed coordinate action, combine duplicate support exactly.
  uint64_t support=0;
  for(int k=0;k<n;k++){
   std::map<int,int> col;
   int x=selected[k];for(int g=0;g<G;g++){
    auto key=keys[g];int w=dim*ch11(i,key[0],key[1])*ch11(j,key[2],key[3]);
    col[v[g][x]]+=w*sign[g][x];
   }
   for(auto [a,w]:col)if(w){cols[k].push_back({a,w});support++;}
   ck(!cols[k].empty(),"nonzero selected");
  }
  totalterms+=support*n;
  std::vector<I> A((size_t)n*n);
  for(int u=0;u<n;u++)for(int v0=0;v0<n;v0++){
   I z=0;for(auto [a,w]:cols[v0])z+=I(w)*at(selected[u],a);
   ck(absI(z)<(I(1)<<58),"block integer bound");A[(size_t)u*n+v0]=z;
  }
  for(int u=0;u<n;u++)for(int v0=0;v0<u;v0++)ck(A[(size_t)u*n+v0]==A[(size_t)v0*n+u],"exact block symmetry");
  std::vector<int64_t> Z((size_t)n*n);std::string path="/tmp/pa16_u4_cone/factor-"+std::to_string(i)+"-"+std::to_string(j)+".bin";
  std::ifstream ff(path,std::ios::binary);ff.read((char*)Z.data(),Z.size()*sizeof(int64_t));ck(ff&&ff.peek()==EOF,"factor bytes");
  I normmax=0;
  for(int u=0;u<n;u++){
   I rn=0;for(int v0=0;v0<n;v0++){
    I z=Z[(size_t)u*n+v0];ck(absI(z)<(I(1)<<58),"factor entry");if(v0>u)ck(z==0,"triangular");rn+=z*z;ck(rn<(I(1)<<116),"factor row norm");
   }
   normmax=std::max(normmax,rn);
  }
  // Dot products exact: every absolute partial sum ≤sqrt(row norm squares product)<2^116.
  // A integer upscaled 2^56 (<2^114); exact residual terms fit signed128.
  std::vector<I> sum(n);
  for(int u=0;u<n;u++)for(int v0=0;v0<=u;v0++){
   I dot=0;
   for(int k=0;k<=v0;k++)dot+=I(Z[(size_t)u*n+k])*Z[(size_t)v0*n+k];
   I d=A[(size_t)u*n+v0]*(I(1)<<56)-dot-(u==v0?reserve:0);
   I z=absI(d);sum[u]+=z;ck(sum[u]<reserve,"strict row residual");if(u!=v0){sum[v0]+=z;ck(sum[v0]<reserve,"strict row residual");}
  }
  I worst=*std::max_element(sum.begin(),sum.end());worstRatioNum=std::max(worstRatioNum,worst);
  std::cout<<"BLOCK "<<i<<" "<<j<<" n "<<n<<" support "<<support<<" rowmax "<<fmt(worst)<<" reserve "<<fmt(reserve)<<" norm "<<fmt(normmax)<<" PASS elapsed "<<sec()<<" rss "<<rss()<<std::endl;
  ck(rss()<3L*1024*1024,"cap");
 }
 ck(totdim==D&&totalterms==83749732,"all block dimensions and support");
 int extra;ck(!(bs>>extra),"no extra blocks");
 std::cout<<"FULL_PASS lookup "<<totalterms<<" maxrow "<<fmt(worstRatioNum)<<" reserve "<<fmt(reserve)<<" elapsed "<<sec()<<" rss "<<rss()<<std::endl;
}
