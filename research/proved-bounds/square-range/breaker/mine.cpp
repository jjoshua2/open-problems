// Independent evaluation of a sum-of-squares certificate for J1-J2 on a periodic A x B cell. Written from the mathematics;
// shares no code with words.cpp / relax.py / proof.py. Input (from export*.py) is data only: operator types with their sites,
// numbers X_ij(r), means' multipliers, multipliers of <[H,A]>, couplings.
//
//   S = sum_{i,j,r} X_ij(r) Re<O_i^+ T_r O_j>  [kind 0]  or  X_ij(r) Re(<O_i^+ [H,T_r O_j]> - <[H,O_i^+] T_r O_j>)  [kind 1]
//       + const + 2 sum_j x0_j <O_j> + sum_e lam_e <[H,A_e]>
//   H = sum_bonds j_b sigma.sigma (integer couplings).  Every state that is averaged over the symmetries obeys S - escale*E = sum_m R_m y_m.
//
// mode "moments": R_m by expansion in matchings on the REAL torus (own canonical form), floor = -R_0 - sum |R_m| most_m, most = 1 or 28.
// mode "states f1 f2 ..": S and E directly from Pauli strings on explicit product-of-cluster states, averaged over the space group.
// A rectangle A != B is treated as the mean of the state and its image on the B x A cell.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <map>
#include <set>
#include <unordered_map>
#include <algorithm>
typedef long double ld; typedef unsigned long long u64; typedef unsigned __int128 u128;
using std::vector; using std::array;
struct Str{double c;int p,n;short s[12];unsigned char o[12];};       // c i^p prod_sites X^x Z^z, o = x + 2z, sites increasing
typedef vector<Str> Poly;
static int L1,L2,A,B,N,turn=0;                                        // A x B: cell in use (turn=1: the turned one)
static int id(int x,int y){x%=A;if(x<0)x+=A;y%=B;if(y<0)y+=B;return x*B+y;}
static Str mul(const Str&a,const Str&b){Str r;r.c=a.c*b.c;r.p=a.p+b.p;r.n=0;int i=0,j=0;
  while(i<a.n||j<b.n){if(r.n>=12)abort();
    if(j==b.n||(i<a.n&&a.s[i]<b.s[j])){r.s[r.n]=a.s[i];r.o[r.n++]=a.o[i++];}
    else if(i==a.n||b.s[j]<a.s[i]){r.s[r.n]=b.s[j];r.o[r.n++]=b.o[j++];}
    else{if((a.o[i]&2)&&(b.o[j]&1))r.p+=2;int o=a.o[i]^b.o[j];if(o){r.s[r.n]=a.s[i];r.o[r.n++]=o;}i++;j++;}}
  r.p&=3;return r;}
static Poly mul(const Poly&a,const Poly&b){Poly r;for(auto&x:a)for(auto&y:b)r.push_back(mul(x,y));return r;}
static Str one(double c,int p){Str r;r.c=c;r.p=p;r.n=0;return r;}
static Str sig(int s,int a){Str r=one(1,a==1?1:0);r.n=1;r.s[0]=s;r.o[0]=a==0?1:a==1?3:2;return r;}      // Y = i X Z
static Poly add(Poly a,const Poly&b,double f){for(auto x:b){x.c*=f;a.push_back(x);}return a;}
static Poly P1(int s,int a){return {sig(s,a)};}
static Poly dot(int a,int b){if(a==b)abort();Poly r;for(int k=0;k<3;k++)r=add(r,mul(P1(a,k),P1(b,k)),1);return r;}
static Poly cross(int a,int b,int k){int u=(k+1)%3,v=(k+2)%3;if(a==b)abort();return add(mul(P1(a,u),P1(b,v)),mul(P1(a,v),P1(b,u)),-1);}
static Poly chi(int a,int b,int c){Poly r;for(int k=0;k<3;k++)r=add(r,mul(P1(a,k),cross(b,c,k)),1);return r;}
static Poly I(Poly a){for(auto&x:a)x.p=(x.p+1)&3;return a;}
static Poly op(int t,const vector<int>&s){switch(t){
  case 0:return I(P1(s[0],2)); case 1:return cross(s[0],s[1],2); case 2:return I(mul(P1(s[0],2),dot(s[1],s[2])));
  case 3:return {one(1,0)}; case 4:return dot(s[0],s[1]); case 5:return I(chi(s[0],s[1],s[2]));
  case 6:return add(mul(P1(s[0],0),P1(s[1],1)),mul(P1(s[0],1),P1(s[1],0)),1);
  case 8:return I(mul(chi(s[0],s[1],s[2]),dot(s[3],s[4]))); case 9:return mul(dot(s[0],s[1]),dot(s[2],s[3]));
  case 10:return mul(cross(s[0],s[1],2),dot(s[2],s[3]));}abort();}
static Poly dag(Poly a){for(auto&x:a){int y=0;for(int i=0;i<x.n;i++)y+=x.o[i]==3;x.p=(8-x.p+2*(y&1))&3;}return a;}
static int J[2];
static Poly comm(const Poly&o){Poly out;static const int dx[8]={1,-1,0,0,1,1,-1,-1},dy[8]={0,0,1,-1,1,-1,1,-1};
  for(auto&s:o){std::map<std::pair<int,int>,int> bonds;
    for(int i=0;i<s.n;i++)for(int d=0;d<8;d++){int x=s.s[i]/B,y=s.s[i]%B,q=id(x+dx[d],y+dy[d]);if(J[d/4])bonds[{std::min<int>(q,s.s[i]),std::max<int>(q,s.s[i])}]=J[d/4];}
    for(auto&b:bonds)for(int k=0;k<3;k++){Str h=mul(sig(b.first.first,k),sig(b.first.second,k));int anti=0;
      for(int i=0;i<s.n;i++)for(int j=0;j<2;j++)if(s.s[i]==h.s[j])anti^=((h.o[j]&1)&(s.o[i]>>1))^((h.o[j]>>1)&(s.o[i]&1));
      if(anti){Str r=mul(h,s);r.c*=2*b.second;out.push_back(r);}}}
  return out;}
// ---- moments
static vector<short> img; static int points;                           // img[(g*N+s0)*N+s]: point operation g, then s0 -> 0, on the L1 x L2 cell
static void images(){points=L1==L2?8:4;img.assign(size_t(points)*N*N,0);auto w=[](int v,int m){v%=m;return v<0?v+m:v;};
  for(int g=0;g<points;g++)for(int s0=0;s0<N;s0++)for(int s=0;s<N;s++){int dx=s/L2-s0/L2,dy=s%L2-s0%L2;if(g&1)dx=-dx;if(g&2)dy=-dy;if(g&4)std::swap(dx,dy);
    img[(size_t(g)*N+s0)*N+s]=w(dx,L1)*L2+w(dy,L2);}}
static short home(int s){return turn?(s%B)*L2+(s/B):s;}                 // site of the cell in use -> site of the L1 x L2 cell
// name of a matching: the image with some site at 0 whose partner of 0 is least, then the least packed number
static u128 canon(const short*q,int k){int low=1<<30,m=0;const short*use[64];int from[64];
  for(int o=0;o<2*k;o++)for(int g=0;g<points;g++){const short*t=&img[(size_t(g)*N+q[o])*N];int first=t[q[o^1]];if(first<low){low=first;m=0;}if(first==low){use[m]=t;from[m++]=o/2;}}
  u128 best=~u128(0);for(int j=0;j<m;j++){const short*t=use[j];int e[3],c=0;for(int i=0;i<k;i++)if(i!=from[j]){int a=t[q[2*i]],b=t[q[2*i+1]];e[c++]=a<b?a*N+b:b*N+a;}
    if(c>1&&e[0]>e[1])std::swap(e[0],e[1]);if(c>2){if(e[1]>e[2])std::swap(e[1],e[2]);if(e[0]>e[1])std::swap(e[0],e[1]);}
    u128 v=0;for(int i=c;i--;)v=v*(u64(N)*N)+e[i];v=v*N+low;v=v*5+k;best=std::min(best,v);}return best;}
struct Hash{size_t operator()(u128 v)const{u64 a=u64(v)*0x9E3779B97F4A7C15ull^u64(v>>64)*0xC2B2AE3D27D4EB4Full;return a^(a>>29);}};
static std::unordered_map<u128,ld,Hash> total,mass; static double odd=0; static size_t strings=0;
static vector<std::pair<u128,double>> cur;
// all ways to pair sites with equal axes; list: sites, axis: their axes, n of them left
static void pairs(const short*list,const char*axis,int n,int*out,int k,double c){
  if(!n){int e[4];for(int i=0;i<k;i++){e[i]=out[i];for(int j=i;j&&e[j]<e[j-1];j--)std::swap(e[j],e[j-1]);}u128 key=0;for(int i=0;i<k;i++)key=key*(u64(N)*N)+e[i];key=key*5+k;cur.push_back({key,c});return;}
  for(int j=1;j<n;j++)if(axis[j]==axis[0]){short l[8];char x[8];int m=0;for(int i=1;i<n;i++)if(i!=j){l[m]=list[i];x[m++]=axis[i];}
    out[k]=std::min(list[0],list[j])*N+std::max(list[0],list[j]);pairs(l,x,m,out,k+1,c);}}
static bool real(const Str&s,double&c){int y=0;for(int i=0;i<s.n;i++)y+=s.o[i]==3;int q=(s.p-y)&3;c=q==0?s.c:-s.c;return !(q&1);}
static void moment(const Poly&p,double f){for(auto&s:p){double c;strings++;if(!real(s,c)){odd+=fabs(c*f);continue;}int odds=0;for(int i=0;i<s.n;i++)odds^=1<<s.o[i];if(odds)continue;if(s.n>8)abort();
    short l[8];char x[8];int out[4];for(int i=0;i<s.n;i++){l[i]=home(s.s[i]);x[i]=s.o[i];}pairs(l,x,s.n,out,0,c*f);}}
static void flush(ld w){std::sort(cur.begin(),cur.end(),[](auto&a,auto&b){return a.first<b.first;});
  for(size_t i=0;i<cur.size();){size_t j=i;double c=0;for(;j<cur.size()&&cur[j].first==cur[i].first;j++)c+=cur[j].second;
    if(c!=0){u128 key=cur[i].first;int k=int(key%5);key/=5;short q[8];for(int a=k;a--;){u64 e=u64(key%(u64(N)*N));key/=u64(N)*N;q[2*a]=e/N;q[2*a+1]=e%N;}
      u128 name=k?canon(q,k):0;total[name]+=w*c;mass[name]+=fabsl(w*c);}i=j;}
  cur.clear();}
// ---- explicit states: every site belongs to a cluster; a table gives the mean of each Pauli string of a cluster
struct State{vector<int> cl,pos,type;vector<vector<double>> tab;vector<vector<short>> g;vector<short> where;ld S=0,E=0,part[8]={0};char name[200];};
static vector<State> states;
static double mean(const State&s,const Str&x){static const int ax[4]={0,1,3,2};double sum=0;     // table digits: 1 X, 2 Y, 3 Z
  short l[12];for(int i=0;i<x.n;i++)l[i]=home(x.s[i]);size_t ng=s.g.size();
  for(size_t q=0;q<ng;q++){const short*cl=&s.where[2*N*q],*sh=cl+N;int c[12],code[12],size[12],m=0;
    for(int i=0;i<x.n;i++){int k=cl[l[i]],j=0;while(j<m&&c[j]!=k)j++;if(j==m){c[m]=k;size[m]=0;code[m++]=0;}code[j]|=ax[x.o[i]]<<sh[l[i]];size[j]++;}
    bool odd=false;for(int j=0;j<m;j++)odd|=size[j]&1;if(odd)continue;                            // one spin of a cluster too many: zero by time reversal
    double v=1;for(int j=0;j<m;j++)v*=s.tab[s.type[c[j]]][code[j]];sum+=v;}
  return sum/ng;}
static ld part_weight=1;
static void direct(const Poly&p,ld w,int part){for(auto&x:p){double c;strings++;if(!real(x,c))continue;int q=0;for(int i=0;i<x.n;i++)q^=1<<x.o[i];if(q)continue; /* half turns and time reversal: zero in every state used here */ for(auto&s:states)if(x.n==0)s.S+=w*c,s.part[part]+=w*c;else{ld v=w*c*mean(s,x);s.S+=v;s.part[part]+=v;}}}
template<class T> static T rd(FILE*f){T v;if(fread(&v,sizeof v,1,f)!=1)abort();return v;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"rb");bool mom=!strcmp(argv[2],"moments");L1=atoi(argv[3]);L2=atoi(argv[4]);N=L1*L2;A=L1;B=L2;images();
  bool ints=rd<int>(f);J[0]=rd<int>(f);J[1]=rd<int>(f);double escale=rd<double>(f);     // S - escale * (sum over the bonds at a site of j sigma.sigma)
  for(int a=5;a<argc&&!mom;a++){State s;FILE*h=fopen(argv[a],"rb");if(!h||rd<int>(h)!=L1||rd<int>(h)!=L2)abort();snprintf(s.name,200,"%s",argv[a]);
    int nc=rd<int>(h),nt=rd<int>(h),ng=rd<int>(h);for(int i=0;i<N;i++)s.cl.push_back(rd<int>(h));for(int i=0;i<N;i++)s.pos.push_back(rd<int>(h));for(int i=0;i<nc;i++)s.type.push_back(rd<int>(h));
    for(int i=0;i<nt;i++){int q=rd<int>(h);vector<double> t(size_t(1)<<(2*q));for(auto&v:t)v=rd<double>(h);s.tab.push_back(t);}
    for(int i=0;i<ng;i++){vector<short> g(N);for(auto&v:g)v=rd<int>(h);s.g.push_back(g);}for(auto&g:s.g){for(int v:g)s.where.push_back(s.cl[v]);for(int v:g)s.where.push_back(2*s.pos[v]);}fclose(h);states.push_back(s);}
  auto number=[&]{return ints?ld(rd<long long>(f)):ld(rd<double>(f));};
  struct Entry{int i,j,x,y;ld w;};struct Blk{int kind;vector<int> t;vector<vector<array<int,2>>> s;vector<ld> lone;vector<Entry> e;};
  int nb=rd<int>(f);vector<Blk> blk(nb);ld constant=0;
  for(auto&b:blk){b.kind=rd<int>(f);int n=rd<int>(f);for(int i=0;i<n;i++){b.t.push_back(rd<int>(f));int m=rd<int>(f);vector<array<int,2>> s;for(int k=0;k<m;k++){int x=rd<int>(f),y=rd<int>(f);s.push_back({x,y});}b.s.push_back(s);}
    int lone=rd<int>(f);if(lone)for(int i=0;i<n;i++)b.lone.push_back(number());long long m=rd<long long>(f);b.e.resize(m);for(auto&e:b.e){e.i=rd<int>(f);e.j=rd<int>(f);e.x=rd<int>(f);e.y=rd<int>(f);e.w=number();}}
  constant=number();int ne=rd<int>(f);vector<int> et;vector<vector<array<int,2>>> es;vector<ld> el;
  for(int i=0;i<ne;i++){et.push_back(rd<int>(f));int m=rd<int>(f);vector<array<int,2>> s;for(int k=0;k<m;k++){int x=rd<int>(f),y=rd<int>(f);s.push_back({x,y});}es.push_back(s);el.push_back(number());}
  if(getenv("SPOIL")){int b,e;double q;if(sscanf(getenv("SPOIL"),"%d,%d,%lf",&b,&e,&q)!=3)abort();Entry&z=blk[b].e[e];printf("spoiled on purpose: block %d entry %d (%d %d; %d %d) weight %.6Lg times %g\n",b,e,z.i,z.j,z.x,z.y,z.w/(4*escale),q);z.w*=q;}
  int turns=L1==L2?1:2;ld share=1.0L/turns;
  for(turn=0;turn<turns;turn++){A=turn?L2:L1;B=turn?L1:L2;
    auto at=[&](const vector<array<int,2>>&s,int x,int y){vector<int> r;for(auto&q:s)r.push_back(id(q[0]+x,q[1]+y));return r;};
    for(int k=0;k<nb;k++){Blk&b=blk[k];int n=b.t.size();vector<Poly> left(n),cleft(n);for(int i=0;i<n;i++){left[i]=dag(op(b.t[i],at(b.s[i],0,0)));if(b.kind)cleft[i]=comm(left[i]);}
      std::map<array<int,3>,std::pair<Poly,Poly>> right;
      for(auto&e:b.e){if(e.w==0)continue;auto it=right.find({e.j,e.x,e.y});if(it==right.end()){Poly q=op(b.t[e.j],at(b.s[e.j],e.x,e.y));it=right.insert({{e.j,e.x,e.y},{q,b.kind?comm(q):Poly()}}).first;}
        Poly p;if(!b.kind)p=mul(left[e.i],it->second.first);else p=add(mul(left[e.i],it->second.second),mul(cleft[e.i],it->second.first),-1);
        if(mom){moment(p,1);flush(e.w*share);}else direct(p,e.w*share,k);}
      for(int i=0;i<n&&b.lone.size();i++){Poly p=op(b.t[i],at(b.s[i],0,0));if(mom){moment(p,1);flush(2*b.lone[i]*share);}else direct(p,2*b.lone[i]*share,k);}
      fprintf(stderr,"cell %d x %d block %d kind %d: %d operators, %zu entries, strings so far %zu\n",A,B,k,b.kind,n,b.e.size(),strings);}
    for(int i=0;i<ne;i++){Poly p=comm(op(et[i],at(es[i],0,0)));if(mom){moment(p,1);flush(el[i]*share);}else direct(p,el[i]*share,6);}
    static const int bx[4]={1,0,1,1},by[4]={0,1,1,-1};
    for(int d=0;d<4;d++){Poly p=dot(id(0,0),id(bx[d],by[d]));if(mom){moment(p,1);flush(-escale*J[d/2]*share);}else for(auto&s:states)for(auto&x:p){double c;if(!real(x,c))abort();s.E+=escale*J[d/2]*share*c*mean(s,x);}}}
  if(mom){total[0]+=constant;ld r0=-total[0],three=0,four=0,big=0;size_t n4=0;for(auto&x:total)if(x.first){ld v=fabsl(x.second);big=std::max(big,v);if(x.first%5==4)four+=v,n4++;else three+=v;}
    ld m=0;for(auto&x:mass)m=std::max(m,x.second);
    printf("cell %d x %d: %zu moments (%zu of four pairs), strings %zu\n-R_0 %.20Lg  sum|R|(<=3 pairs) %.12Lg  sum|R|(4 pairs) %.12Lg  largest |R| %.6Lg  largest partial mass 2^%.2Lf\nfloor(in units of escale: multiply by %.17g) %.20Lg\nFLOOR %.15Lf   FLOOR without the remainder %.15Lf\n",
      L1,L2,total.size()-1,n4,strings,r0,three,four,big,log2l(m),1/(4*escale),r0-three-28*four,(r0-three-28*four)/(4*escale)/J[0],r0/(4*escale)/J[0]);
    if(argc>5){FILE*o=fopen(argv[5],"wb");for(auto&x:total){double v=x.second;fwrite(&x.first,16,1,o);fwrite(&v,8,1,o);}fclose(o);}}
  else{ // remainder on the states: for up to three pairs the moment is the mean of XX YY ZZ; four pairs enter as an allowance of 28 |R|
    vector<ld> rest(states.size());ld r0=0,room=0;if(getenv("TOTAL")){turn=0;FILE*o=fopen(getenv("TOTAL"),"rb");u128 key;double v;
      while(fread(&key,16,1,o)==1&&fread(&v,8,1,o)==1){if(!key){r0=v;continue;}int k=int(key%5);key/=5;if(k==4){room+=28*fabs(v);continue;}
        int e[3]={int(key%N),0,0};key/=N;for(int i=1;i<k;i++){e[i]=int(key%(u64(N)*N));key/=u64(N)*N;}
        Str x=one(1,0);for(int i=0;i<k;i++){Str a=mul(sig(e[i]/N,i),sig(e[i]%N,i));x=mul(x,a);}double c;if(!real(x,c))abort();
        for(size_t i=0;i<states.size();i++)rest[i]+=ld(v)*c*mean(states[i],x);}fclose(o);}
    for(size_t i=0;i<states.size();i++){State&s=states[i];ld u=4*escale*J[0];if(getenv("TOTAL"))printf("%-28s S - E/N - sum R y = %.3Le (allowance for four pairs %.3Le)\n",s.name,(s.S+constant-s.E-r0-rest[i])/u,room/u);}
    for(auto&s:states){s.S+=constant;ld u=4*escale*J[0];printf("%-28s E/N %.12Lf  S %.12Lf  E/N - S = %.12Lf   [blocks",s.name,s.E/u,s.S/u,(s.E-s.S)/u);for(int k=0;k<nb;k++)printf(" %.4Lf",s.part[k]/u);printf(" ; stationarity %.4Lf]\n",s.part[6]/u);}}
}
