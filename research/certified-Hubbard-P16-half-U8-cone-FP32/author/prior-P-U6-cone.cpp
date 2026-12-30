#include <bits/stdc++.h>
#include <sys/resource.h>
#include <omp.h>
#include <gmpxx.h>
using namespace std;
using I128=__int128_t;
const int D=12870,G=64,steps=160;
int N=0; uint64_t rawExpected=0;
const double cap=1750;
auto start=chrono::steady_clock::now();
double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
long rss(){struct rusage u{};getrusage(RUSAGE_SELF,&u);return u.ru_maxrss;}
void guard(){if(elapsed()>cap||rss()>3L*1024*1024)throw runtime_error("resource cap");}
void req(bool x,const string&s){if(!x)throw runtime_error(s);}
string dec(I128 x){if(!x)return"0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
struct Hop{uint16_t dst;int8_t sign;};
struct Row{uint16_t a,b;uint8_t size,diag;uint16_t block;};
int masks[D],indexmask[65536],pos[G][16],phase[G][16];
int16_t act[G][D];
vector<Hop> hop[D];
int grepr[D],arepr[D],blockof[D];vector<int> ups;
vector<Row> rows;
vector<int32_t> tab;
inline int sgn(int x){return x<0?-1:1;}
inline int idx(int x){return abs(x)-1;}
inline int pop(int x){return __builtin_popcount((unsigned)x);}
inline int site(int x,int y){return (x&3)+4*(y&3);}
inline int lookup(int a,int b){
 int g=grepr[a],v=act[g][b];
 int k=tab[(size_t)blockof[a]*D+idx(v)];
 return sgn(act[g][a])*sgn(v)*k;
}
void build(){
 fill(indexmask,indexmask+65536,-1);int z=0;for(int m=0;m<65536;m++)if(pop(m)==8){indexmask[m]=z;masks[z++]=m;} req(z==D,"D");
 map<pair<int,int>,int> bonds;
 for(int x=0;x<4;x++)for(int y=0;y<4;y++){
  int a=site(x,y),b=site(x+1,y),c=site(x,y+1);
  req(bonds.emplace(minmax(a,b),-1).second,"bond x");
  req(bonds.emplace(minmax(a,c),-1).second,"bond y");
 }
 req(bonds.size()==32,"bonds");
 int g=0;
 for(int x=0;x<4;x++)for(int rx=0;rx<2;rx++)for(int y=0;y<4;y++)for(int ry=0;ry<2;ry++,g++){
  for(int i=0;i<16;i++){
   int a=rx?3-i%4:i%4,b=ry?3-i/4:i/4;
   pos[g][i]=site(a+x,b+y);phase[g][i]=1;
  }
  for(auto [ab,t]:bonds){auto [a,b]=ab;req(bonds.at(minmax(pos[g][a],pos[g][b]))==t*phase[g][a]*phase[g][b],"signed graph");}
  for(int k=0;k<D;k++){
   int m=masks[k],v=0,sign=1;
   for(int i=0;i<16;i++)if(m>>i&1){int p=pos[g][i];sign*=phase[g][i];if(pop(v>>(p+1))&1)sign=-sign;v|=1<<p;}
   act[g][k]=sign*(indexmask[v]+1);req(act[g][k]!=0,"wedge");
  }
 }
 req(g==G,"group");
 long nh=0;
 for(int k=0;k<D;k++){
  int m=masks[k];
  for(auto [ab,t]:bonds){auto [a,b]=ab;if(((m>>a)^(m>>b))&1){
   int src=(m>>a&1)?a:b,dst=src==a?b:a;
   int u=m^(1<<src);int sign=t*((pop(m&((1<<src)-1))+pop(u&((1<<dst)-1)))&1?-1:1);
   hop[k].push_back({(uint16_t)indexmask[u^(1<<dst)],(int8_t)sign});nh++;
  }}
  sort(hop[k].begin(),hop[k].end(),[](Hop a,Hop b){return a.dst<b.dst;});
 }
 req(nh==219648,"hop census");
 // All single-species CAR links, reverse and all signed symmetry transformations.
 uint64_t car=0;
 for(int i=0;i<D;i++)for(auto h:hop[i]){
  auto findhop=[&](int a,int b,int s){auto &v=hop[a];auto p=lower_bound(v.begin(),v.end(),b,[](Hop h,int k){return h.dst<k;});return p!=v.end()&&p->dst==b&&p->sign==s;};
  req(findhop(h.dst,i,h.sign),"reverse CAR");
  for(int g=0;g<G;g++){int ai=act[g][i],aj=act[g][h.dst];req(findhop(idx(ai),idx(aj),h.sign*sgn(ai)*sgn(aj)),"CAR equivariance");car++;}
 }
 // Actual P graph bipartite and connected; literal nearest links, both seam signs −1.
 auto eps=[](int i){return ((i%4+i/4)&1)?-1:1;};
 set<int> reachable={0};for(int k=0;k<16;k++)for(auto [ab,z]:bonds){
  auto [a,b]=ab;req(z==-1&&eps(a)*eps(b)==-1,"P bipartite signed bond");
  if(reachable.count(a)||reachable.count(b)){reachable.insert(a);reachable.insert(b);}
 }
 req(reachable.size()==16,"connected graph");
 vector<int> comp(D),chi(D);
 for(int a=0;a<D;a++){
  comp[a]=indexmask[masks[a]^65535];chi[a]=1;
  for(int i=0;i<16;i++)if(masks[a]>>i&1)chi[a]*=((i&1)?-1:1)*eps(i);
  req(comp[a]>=0,"complement");
 }
 uint64_t phcar=0,phsp=0;
 for(int a=0;a<D;a++){
  req(comp[comp[a]]==a,"PH involution");
  for(auto h:hop[a]){
   auto &v=hop[comp[a]];int b=comp[h.dst],target=h.sign*chi[a]*chi[h.dst];
   auto p=lower_bound(v.begin(),v.end(),b,[](Hop h,int k){return h.dst<k;});
   req(p!=v.end()&&p->dst==b&&p->sign==target,"PH complement CAR");phcar++;
  }
  for(int g=0;g<G;g++){
   int v=act[g][a],w=act[g][comp[a]];
   req(comp[idx(v)]==idx(w)&&sgn(v)*chi[idx(v)]==chi[a]*sgn(w),"PH spatial char +1");phsp++;
  }
 }
 req(phcar==219648&&phsp==G*D,"PH census");
 cout<<"exact P PH CAR "<<phcar<<" spatial complement "<<phsp<<" connected "<<reachable.size()<<endl;
 for(int a=0;a<D;a++){
  grepr[a]=0;arepr[a]=a;
  for(int g=0;g<G;g++)if(idx(act[g][a])<arepr[a]){arepr[a]=idx(act[g][a]);grepr[a]=g;}
  if(arepr[a]==a){blockof[a]=ups.size();ups.push_back(a);}
 }
 req(ups.size()==283,"up reps");for(int a=0;a<D;a++)blockof[a]=blockof[arepr[a]];
 tab.resize(ups.size()*(size_t)D);rows.reserve(2617648);
 uint64_t cover=0,invalid=0,rawvis=0,zeros=0,orbitchecks=0;int unsignedpairs=0;
 for(int k=0;k<(int)ups.size();k++){
  int a=ups[k];vector<int> stab;for(int g=0;g<G;g++)if(idx(act[g][a])==a)stab.push_back(g);
  int32_t* t=tab.data()+(size_t)k*D;
  vector<uint8_t> done(D);
  for(int b=0;b<D;b++)if(!done[b]){
   // The smallest unvisited down index is canonical in stabilizer orbit.
   vector<int> seen;int sz=0;bool bad=false;
   map<int,int> members;
   for(int g:stab){
    int v=act[g][b],d=idx(v),s=sgn(v)*sgn(act[g][a]);req(d>=b,"min down");
    if(auto p=members.find(d);p!=members.end()){if(p->second!=s)bad=true;}else members[d]=s;
   }
   sz=members.size();req(G%stab.size()==0,"stab factor");int size=G/stab.size()*sz;req(size<=64,"orbit size");unsignedpairs++;
   int id=0;
   if(!bad){
    req(members[b]==1,"representative sign");id=rows.size()+1;
    rows.push_back({(uint16_t)a,(uint16_t)b,(uint8_t)size,(uint8_t)(6*pop(masks[a]&masks[b])),(uint16_t)k});
    cover+=size;rawvis+=hop[a].size()+hop[b].size();
   }else invalid+=size;
   for(auto [d,s]:members){req(!done[d],"orbit overlap");done[d]=1;t[d]=bad?0:s*id;}
  }
 }
 N=rows.size();rawExpected=rawvis;
 req(N>0&&N<=2617648&&unsignedpairs==2617648&&cover+invalid==(uint64_t)D*D&&rawvis<=64ULL*N,"full orbit census");
 uint64_t char2=0;
 for(int g=0;g<G;g++){int c=0;for(int a=0;a<D;a++)if(idx(act[g][a])==a)c+=sgn(act[g][a]);char2+=(int64_t)c*c;}
 req(char2==64ULL*N,"signed Burnside count");
 cout<<"signed char square sum "<<char2<<" actual N "<<N<<" rawExpected "<<rawExpected<<endl;
 // Full physical orbit closure: every g action of each canonical allowed row maps back with correct sign.
 // Number of distinct images and full orbit weights checked via exact stabilizer count.
 for(int i=0;i<N;i++){
  auto r=rows[i];int stable=0;req(lookup(r.a,r.b)==i+1,"lookup rep");
  for(int g=0;g<G;g++){
   int a=act[g][r.a],b=act[g][r.b];int j=lookup(idx(a),idx(b));
   req(j==sgn(a)*sgn(b)*(i+1),"full orbit equivariance");orbitchecks++;
   stable+=idx(a)==r.a&&idx(b)==r.b;
  }
  req(G==stable*r.size,"exact size");
 }
 cout<<"census D "<<D<<" G "<<G<<" rows "<<N<<" full signed cover "<<cover<<" forbidden cover "<<invalid<<" unsigned "<<unsignedpairs<<" hop checks "<<car<<" orbit checks "<<orbitchecks<<" raw visits "<<rawvis<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 guard();
}
vector<double> root,invroot;
void prepare(){root.resize(N);invroot.resize(N);for(int i=0;i<N;i++){root[i]=sqrt((double)rows[i].size);invroot[i]=1/root[i];}}
void matvec(const vector<double>& x,vector<double>& y,vector<double>& tmp){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<N;i++)tmp[i]=x[i]*invroot[i];
 #pragma omp parallel for schedule(static)
 for(int i=0;i<N;i++){
  Row r=rows[i];double z=-r.diag*tmp[i];
  for(auto h:hop[r.a]){int j=lookup(h.dst,r.b);if(j)z+=(h.sign*sgn(j))*tmp[idx(j)];}
  const int32_t*t=tab.data()+(size_t)r.block*D;
  for(auto h:hop[r.b]){int j=t[h.dst];if(j)z+=(h.sign*sgn(j))*tmp[idx(j)];}
  y[i]=root[i]*z;
 }
}
// Fixed deterministic pairwise-block reduction (one sum per equal static contiguous block, then serial).
double dot(const vector<double>& a,const vector<double>&b){
 const int block=4096,nb=(N+block-1)/block;vector<double> p(nb);
 #pragma omp parallel for schedule(static)
 for(int k=0;k<nb;k++){int l=k*block,h=min(N,l+block);double s=0;for(int i=l;i<h;i++)s+=a[i]*b[i];p[k]=s;}
 double s=0;for(double x:p)s+=x;return s;
}
vector<double> init(){
 vector<double> x(N);uint64_t count=0;
 for(int i=0;i<N;i++)if(rows[i].a==rows[i].b){x[i]=root[i];count+=rows[i].size;}
 req(count==D,"identity norm");
 for(double&v:x)v/=sqrt((double)D);
 return x;
}
void saveD(const string&name,const vector<double>&x){ofstream f(name,ios::binary);f.write((const char*)x.data(),x.size()*sizeof(double));req(bool(f),"save");}
vector<double> readD(const string&name,int n){vector<double>x(n);ifstream f(name,ios::binary);f.read((char*)x.data(),n*sizeof(double));req(bool(f)&&f.peek()==EOF,"read");return x;}
void first(){
 vector<double> x=init(),prev(N),y(N),tmp(N),ab(2*steps);
 double bp=0;auto t=elapsed();
 for(int k=0;k<steps;k++){
  guard();matvec(x,y,tmp);
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++)y[i]-=bp*prev[i];
  double a=dot(x,y);
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++)y[i]-=a*x[i];
  double b=sqrt(dot(y,y));req(isfinite(a)&&isfinite(b)&&b>0,"lanczos breakdown");
  ab[2*k]=a;ab[2*k+1]=b;
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++)y[i]/=b;
  prev.swap(x);x.swap(y);bp=b;
  if(k==0){double dt=elapsed()-t;cout<<"first sweep seconds "<<dt<<" projected 319 "<<dt*319<<" rss "<<rss()<<endl;req(dt*319+elapsed()+60<cap,"preflight time");}
  if((k+1)%20==0)cout<<"first "<<k+1<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 }
 saveD("ab.bin",ab);
}
void second(){
 auto ab=readD("ab.bin",2*steps),c=readD("ritz.bin",steps);
 vector<double>x=init(),prev(N),y(N),tmp(N),sum(N);
 for(int k=0;k<steps;k++){
  guard();
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++)sum[i]+=c[k]*x[i];
  if(k==steps-1)break;
  matvec(x,y,tmp);double bp=k?ab[2*k-1]:0,a=ab[2*k],b=ab[2*k+1];
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++){y[i]-=bp*prev[i];y[i]-=a*x[i];y[i]/=b;}
  prev.swap(x);x.swap(y);
  if((k+1)%20==0)cout<<"second "<<k+1<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 }
 // one physical-coordinate quantization; do not optimize q after freeze.
 double norm=sqrt(dot(sum,sum));req(isfinite(norm)&&norm>0,"ritz norm");
 double mx=0;
 for(int i=0;i<N;i++){sum[i]=(sum[i]/norm)*invroot[i];mx=max(mx,abs(sum[i]));}
 req(isfinite(mx)&&mx>0,"max");
 vector<int64_t> q(N);for(int i=0;i<N;i++){q[i]=llround(sum[i]/mx*1e12);req(abs(q[i])<=1000000000000LL,"q bound");}
 ofstream f("q.bin",ios::binary);f.write((const char*)q.data(),q.size()*sizeof(int64_t));req(bool(f),"q save");
 cout<<setprecision(17)<<"Ritz reconstruction norm "<<norm<<" physical max "<<mx<<" q length "<<N<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
}
void exact(){
 vector<int64_t>q(N);ifstream f("q.bin",ios::binary);f.read((char*)q.data(),q.size()*sizeof(int64_t));req(bool(f)&&f.peek()==EOF,"q input");
 for(auto v:q)req(abs(v)<=1000000000000LL,"q bound");
 I128 norm=0,H=0,H2=0;uint64_t nnz=0,vis=0;
 // Exact physical rep H = H_attr +48; full residual from orbit weighted complete signed row action.
 for(int i=0;i<N;i++){
  if(i%200000==0)guard();Row r=rows[i];int64_t v=q[i],z=(48-r.diag)*v;
  for(auto h:hop[r.a]){int j=lookup(h.dst,r.b);if(j)z+=(h.sign*sgn(j))*q[idx(j)];vis++;}
  const int32_t*t=tab.data()+(size_t)r.block*D;
  for(auto h:hop[r.b]){int j=t[h.dst];if(j)z+=(h.sign*sgn(j))*q[idx(j)];vis++;}
  req(abs(z)<=112000000000000LL,"Hv int64 bound");
  norm+=(I128)r.size*v*v;H+=(I128)r.size*v*z;H2+=(I128)r.size*z*z;nnz+=v!=0;
 }
 req(norm>0&&H2>0&&vis==rawExpected,"exact moments");
 cout<<"EXACT N "<<dec(norm)<<" H "<<dec(H)<<" H2 "<<dec(H2)<<" nnz "<<nnz<<" visits "<<vis<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
}
using U128=__uint128_t;
using U256=mpz_class;
constexpr int64_t ellNum=-58552218091567LL,denEll=1000000000000LL;
const I128 scaleC=(I128)1<<24;
U128 abs128(I128 x){return x<0?(U128)(-x):(U128)x;}
void cone(){
 auto ab=readD("ab.bin",2*steps),c=readD("resolve.bin",steps);
 vector<double>x=init(),prev(N),y(N),tmp(N),sum(N);
 for(int k=0;k<steps;k++){
  guard();
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++)sum[i]+=c[k]*x[i];
  if(k==steps-1)break;
  matvec(x,y,tmp);double bp=k?ab[2*k-1]:0,a=ab[2*k],b=ab[2*k+1];
  #pragma omp parallel for schedule(static)
  for(int i=0;i<N;i++){y[i]-=bp*prev[i];y[i]-=a*x[i];y[i]/=b;}
  prev.swap(x);x.swap(y);
  if((k+1)%20==0)cout<<"cone replay "<<k+1<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 }
 // Exact transpose symmetry fixed before sole coefficient quantization, no normalization.
 vector<int64_t> q(N);
 for(int i=0;i<N;i++){
  Row r=rows[i];int k=lookup(r.b,r.a);req(k&&rows[idx(k)].size==r.size,"transpose orbit");
  req(lookup(rows[idx(k)].b,rows[idx(k)].a)==sgn(k)*(i+1),"transpose involution");
  if(idx(k)<i)continue;
  double v=sum[i]*invroot[i],w=sgn(k)*sum[idx(k)]*invroot[idx(k)];
  double z=ldexp((v+w)*.5,24);req(isfinite(z)&&abs(z)<ldexp(1.,51),"C quantization magnitude");
  q[i]=llround(z);q[idx(k)]=sgn(k)*q[i];
 }
 int64_t mx=0;uint64_t nz=0;
 for(int i=0;i<N;i++){Row r=rows[i];int k=lookup(r.b,r.a);req(q[i]==sgn(k)*q[idx(k)],"exact C transpose");mx=max(mx,abs(q[i]));nz+=q[i]!=0;}
 req(mx>0,"C nonzero");
 ofstream f("C.bin",ios::binary);f.write((const char*)q.data(),q.size()*sizeof(int64_t));req(bool(f),"C save");
 cout<<"C frozen count "<<N<<" max int "<<mx<<" nonzero "<<nz<<" scale 2^24 elapsed "<<elapsed()<<" rss "<<rss()<<endl;
}
vector<int64_t> readC(){
 vector<int64_t>q(N);ifstream f("C.bin",ios::binary);f.read((char*)q.data(),q.size()*sizeof(int64_t));req(bool(f)&&f.peek()==EOF,"C input");
 int64_t mx=0;for(int i=0;i<N;i++){Row r=rows[i];int k=lookup(r.b,r.a);req(k&&q[i]==sgn(k)*q[idx(k)],"C transpose proof");req(abs(q[i])<(1LL<<51),"C integer bound");mx=max(mx,abs(q[i]));}
 req(mx>0,"C nonzero");return q;
}
void residual(){
 auto q=readC();U256 sq=0;U128 maxres=0;uint64_t vis=0;
 for(int i=0;i<N;i++){
  if(i%200000==0)guard();Row r=rows[i];int64_t v=q[i],z=-r.diag*v;
  for(auto h:hop[r.a]){int j=lookup(h.dst,r.b);if(j)z+=(h.sign*sgn(j))*q[idx(j)];vis++;}
  const int32_t*t=tab.data()+(size_t)r.block*D;
  for(auto h:hop[r.b]){int j=t[h.dst];if(j)z+=(h.sign*sgn(j))*q[idx(j)];vis++;}
  req(abs(z)<(1LL<<58),"A C int64 bound");
  I128 rr=(I128)denEll*z-(I128)ellNum*v-(r.a==r.b?(I128)denEll*scaleC:0);
  U128 ar=abs128(rr);req(ar<((U128)1<<110),"residual overflow");maxres=max(maxres,ar);
  // max sum <= full 165M*2^220 < 2^248, checked uint256.
  U256 a((unsigned long)(ar>>64));a<<=64;a+=(unsigned long)ar;sq+=U256((unsigned long)r.size)*a*a;
 }
 req(vis==rawExpected,"residual complete");
 U256 den((unsigned long)denEll);den*=(1<<24);U256 threshold=den*den;
 cout<<"C RESIDUAL sq "<<sq<<" threshold "<<threshold<<" maxnum "<<dec((I128)maxres)<<" visits "<<vis<<" ratio "<<setprecision(18)<<sq.get_d()/threshold.get_d()<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
 cout<<(sq<threshold?"RESIDUAL PASS":"RESIDUAL NONWIN")<<endl;
 if(sq>=threshold)throw runtime_error("residual scoped nonwin; stop before PSD");
}
int irrepdim(int i){return i==4?2:1;}
int m11(int i,int a,int r){if(i==4){int v[4]={1,0,-1,0};return v[a];}return ((i/2*a+i%2*r)&1)?-1:1;}
void blocks(){
 auto q=readC();
 ifstream in("blocks.txt");req(bool(in),"block input");
 uint64_t terms=0,ranks=0,weighted=0,squares=0;
 bool pass=true;
 const I128 reserve=(I128)1<<70; // 2^-10 times 2^80
 for(int l=0;l<25;l++){
  int i,j,n;in>>i>>j>>n;req(bool(in)&&i==l/5&&j==l%5&&n>0&&n<=800,"block metadata");
  vector<int> sel(n);for(int&v:sel){in>>v;req(v>=0&&v<D,"block selected");}
  req(bool(in)&&set<int>(sel.begin(),sel.end()).size()==(size_t)n,"block independent index");
  int d=irrepdim(i)*irrepdim(j);weighted+=d*n;ranks+=n;squares+=(uint64_t)n*n;
  vector<vector<pair<int,int>>> w(n);
  for(int k=0;k<n;k++){
   map<int,int> ws;int g=0;
   for(int a=0;a<4;a++)for(int r=0;r<2;r++)for(int b=0;b<4;b++)for(int s=0;s<2;s++,g++){
    int c=d*m11(i,a,r)*m11(j,b,s),v=act[g][sel[k]];
    if(c)ws[idx(v)]+=c*sgn(v);
   }
   req(g==64,"matrix-unit sum");
   int mass=0;for(auto [v,c]:ws)if(c){w[k].push_back({v,c});mass+=abs(c);}
   req(mass>0&&mass<=256,"matrix unit L1");terms+=(uint64_t)n*w[k].size();
  }
  vector<I128>A((size_t)n*n);
  #pragma omp parallel for schedule(static)
  for(int u=0;u<n;u++)for(int v=0;v<n;v++){
    I128 z=0;for(auto [k,c]:w[v]){int h=lookup(sel[u],k);if(h)z+=(I128)c*sgn(h)*q[idx(h)];}
    A[(size_t)u*n+v]=z;
  }
  for(int u=0;u<n;u++)for(int v=0;v<n;v++){req(A[(size_t)u*n+v]==A[(size_t)v*n+u],"exact compressed symmetry");req(abs128(A[(size_t)u*n+v])<((U128)1<<58),"block integer overflow");}
  // Fixed long-double Cholesky proposal for A/2^24 minus 2^-10 I.
  // Numerical factor status is not evidence; only exact directed residual proves.
  vector<long double>L((size_t)n*n);bool chol=true;long double minpivot=numeric_limits<long double>::infinity();
  for(int u=0;u<n&&chol;u++)for(int v=0;v<=u;v++){
   long double z=ldexp((long double)A[(size_t)u*n+v],-24)-(u==v?ldexp(1.L,-10):0.L);
   for(int k=0;k<v;k++)z-=L[(size_t)u*n+k]*L[(size_t)v*n+k];
   if(u==v){if(!(z>0)||!isfinite(z)){chol=false;break;}minpivot=min(minpivot,z);L[(size_t)u*n+v]=sqrt(z);}
   else L[(size_t)u*n+v]=z/L[(size_t)v*n+v];
  }
  if(!chol){cout<<"BLOCK "<<i<<" "<<j<<" n "<<n<<" FACTOR NONWIN"<<endl;throw runtime_error("fixed Cholesky scoped nonwin");}
  vector<int64_t>Z((size_t)n*n);
  U128 maxnorm=0;
  for(int u=0;u<n;u++){
   U128 norm=0;
   for(int v=0;v<=u;v++){
    long double z=ldexp(L[(size_t)u*n+v],40);req(isfinite(z)&&abs(z)<ldexp(1.L,58),"factor int bound");
    int64_t qz=llround(z);Z[(size_t)u*n+v]=qz;norm+=(U128)((I128)qz*qz);
    req(norm<((U128)1<<116),"factor norm bound");
   }
   maxnorm=max(maxnorm,norm);
  }
  vector<U128> residuals(n);
  #pragma omp parallel for schedule(static)
  for(int u=0;u<n;u++){
   U128 rs=0;
   for(int v=0;v<n;v++){
    I128 z=0;
    for(int k=0;k<=min(u,v);k++)z+=(I128)Z[(size_t)u*n+k]*Z[(size_t)v*n+k];
    // Exact dot bounded in abs by Cauchy-Schwarz max squared norm <2^116, also all partial sums.
    I128 delta=A[(size_t)u*n+v]*((I128)1<<56)-z-(u==v?reserve:0);
    rs+=abs128(delta); // <=800*(2^114+2^116+2^70)<2^126
   }
   residuals[u]=rs;
  }
  U128 mx=*max_element(residuals.begin(),residuals.end());
  bool ok=mx<(U128)reserve;pass&=ok;
  cout<<"BLOCK "<<i<<" "<<j<<" n "<<n<<" terms "<<accumulate(w.begin(),w.end(),(uint64_t)0,[](uint64_t x,const auto&v){return x+v.size();})*n<<" minpivot "<<setprecision(16)<<minpivot<<" rowmax "<<dec((I128)mx)<<" reserve "<<dec(reserve)<<" margin "<<ldexp((long double)(reserve-(I128)mx),-80)<<" norm "<<dec((I128)maxnorm)<<" "<<(ok?"PASS":"NONWIN")<<" time "<<elapsed()<<" rss "<<rss()<<endl;
  ofstream f("factor-"+to_string(i)+"-"+to_string(j)+".bin",ios::binary);f.write((char*)Z.data(),Z.size()*sizeof(int64_t));req(bool(f),"factor write");
  guard();
  if(!ok)throw runtime_error("fixed exact PSD scoped nonwin");
 }
 req(weighted==D&&squares==N&&terms==83784796,"all block counts");
 cout<<"BLOCK TOTAL rank sum "<<ranks<<" weighted "<<weighted<<" squares "<<squares<<" support "<<terms<<" "<<(pass?"ALL PSD PASS":"PSD NONWIN")<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;
}


int main(int argc,char**argv){
 try{
  req(argc==2,"mode");omp_set_num_threads(2);build();prepare();
  string m=argv[1];if(m=="first")first();else if(m=="second")second();else if(m=="exact")exact();else if(m=="cone")cone();else if(m=="residual")residual();else if(m=="blocks")blocks();else throw runtime_error("mode");
  guard();cout<<"DONE "<<m<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;return 0;
 }catch(exception&e){cerr<<"STOP "<<e.what()<<" elapsed "<<elapsed()<<" rss "<<rss()<<endl;return 1;}
}
