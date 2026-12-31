#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using I=__int128_t;using LL=long long;using UI=__uint128_t;using U64=uint64_t;
const int K=5,R=9,P=59049,E=100,N=P*E,ST[5]={1,9,81,729,6561},W[5]={1200,3000,3600,3000,1200},D[5]={300,8100,15600,8100,300},T[4]={2000,4000,4000,2000},S=12000;
const I Q=2000000000000LL,QMAX=10000000000000000LL, RMAX=I(4000000)*QMAX, DENMAX=I(2)*S*QMAX, LIM=(I(1)<<125);
int lookup[32][32],up[E],dn[E],occ[E][K];vector<pair<int,int>> hops[E];
double t0,limit;
string str(I x){if(x==0)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
void req(bool x,const char*m){if(!x)throw runtime_error(m);}
double secs(){return omp_get_wtime()-t0;}
void guard(){ifstream f("/proc/meminfo");string s;long x;bool found=false;while(f>>s>>x){string z;getline(f,z);if(s=="MemAvailable:"){req(x>=1048576,"aggregate memory");found=true;break;}}req(found,"mem guard");req(secs()<limit,"time guard");}
// Exact unsigned 256-bit product in low-to-high base-2^64 limbs. Every temporary is bounded below 2^128.
array<U64,4> mul256(UI a,UI b){
 U64 x0=U64(a),x1=U64(a>>64),y0=U64(b),y1=U64(b>>64);
 UI p00=UI(x0)*y0,p01=UI(x0)*y1,p10=UI(x1)*y0,p11=UI(x1)*y1;
 UI s1=(p00>>64)+U64(p01)+UI(U64(p10));
 UI s2=(p01>>64)+(p10>>64)+UI(U64(p11))+(s1>>64);
 UI s3=(p11>>64)+(s2>>64);req((s3>>64)==0,"limb overflow");
 return {U64(p00),U64(s1),U64(s2),U64(s3)};
}
int cmp256(const array<U64,4>&a,const array<U64,4>&b){for(int i=3;i>=0;i--)if(a[i]!=b[i])return a[i]<b[i]?-1:1;return 0;}
bool fracless(I a,I b,I c,I d){
 req(b>0&&d>0,"ratio denom");
 if((a<0)!=(c<0))return a<0;
 int v=cmp256(mul256(UI(a<0?-a:a),UI(d)),mul256(UI(c<0?-c:c),UI(b)));
 return a<0?v>0:v<0;
}
void wide_controls(){
 UI a=(UI(1)<<100)+3,b=(UI(1)<<100)+5;
 auto c=mul256(a,b);
 req(c[0]==15&&c[1]==(U64(1)<<39)&&c[2]==0&&c[3]==(U64(1)<<8),"wide product known exact");
 req(fracless(-I(a),I(b),-I(b),I(a))==false&&fracless(-I(b),I(a),-I(a),I(b))==true,"negative wide compare");
 req(!fracless(I(a),I(a),I(b),I(b))&&!fracless(I(b),I(b),I(a),I(a)),"wide ratio equality");
 auto q=mul256(~UI(0),~UI(0));req(q[0]==1&&q[1]==0&&q[2]==~U64(1)&&q[3]==~U64(0),"wide all-limb carry");
}
I floorq(I n,I d){req(d>0,"nonpositive denominator");return n>=0?n/d:-((-n+d-1)/d);}
int car(int u,int i,int j){req(((u>>i)&1)&&!((u>>j)&1),"bad hop");int sign=((__builtin_popcount((unsigned)(u&((1<<i)-1))))%2)?-1:1;u^=1<<i;sign*=((__builtin_popcount((unsigned)(u&((1<<j)-1))))%2)?-1:1;return sign;}
struct M{array<int,5>a;int j,ph;};
int main(int argc,char**argv){try{
 req(argc==4,"need sector q path and prior rows");string sector=argv[1];int nd=sector=="22"?2:sector=="23"?3:0;req(nd>0,"wrong sector");
 t0=omp_get_wtime();limit=stod(getenv("REMAINING_LOCAL"));omp_set_num_threads(2);guard();
 wide_controls();req(floorq(-1,2)==-1&&floorq(-4,2)==-2&&floorq(1,2)==0,"negative floor control");
 // q<=1e16, de<=186000, ph<=540000, electron hops<=8, phonon contribution <= 4*2*sum(W)*22*qmax.
 req(RMAX*Q<LIM&&DENMAX<LIM&&1000*RMAX+287*DENMAX<LIM,"128 bound");
 memset(lookup,-1,sizeof lookup);int e=0;for(int u=0;u<32;u++)for(int d=0;d<32;d++)if(__builtin_popcount((unsigned)u)==2&&__builtin_popcount((unsigned)d)==nd){lookup[u][d]=e;up[e]=u;dn[e]=d;for(int i=0;i<K;i++)occ[e][i]=((u>>i)&1)+((d>>i)&1);e++;}req(e==E,"electronic rows");
 int edges=0;for(e=0;e<E;e++)for(int i=0;i<4;i++)for(int s=0;s<2;s++){int a=s?dn[e]:up[e];if(((a>>i)^(a>>(i+1)))&1){int begin=((a>>i)&1)?i:i+1,end=begin==i?i+1:i;req(car(a,begin,end)==1,"literal CAR sign");int v=lookup[s?up[e]:a^(3<<i)][s?a^(3<<i):dn[e]];req(v>=0,"hop sector");hops[e].push_back({v,T[i]});edges++;}}
 req(edges==480,"edge count");for(e=0;e<E;e++)for(auto [h,t]:hops[e])req(find(hops[h].begin(),hops[h].end(),make_pair(e,t))!=hops[h].end(),"adjoint");
 ifstream f(argv[2],ios::binary);vector<LL> q(N);f.read((char*)q.data(),N*sizeof(LL));req(f.gcount()==N*sizeof(LL)&&f.peek()==EOF,"q byte length");
 LL qmin=LLONG_MAX,qmax=0;for(LL v:q){req(v>0&&I(v)<=QMAX,"q positive cap");qmin=min(qmin,v);qmax=max(qmax,v);}
 vector<M> all(100000);for(int m=0;m<100000;m++){int z=m;auto&a=all[m];a.j=a.ph=0;for(int i=0;i<K;i++){a.a[i]=z%10;z/=10;a.j+=min(a.a[i],8)*ST[i];a.ph+=5*W[i]*a.a[i];}} 
 ifstream prior(argv[3]);string row;getline(prior,row);req(row.find("minimum_margin")!=string::npos,"prior header");vector<string> priorMargin(E);vector<int> priorArg(E,-1);int pe,pu,pd,pr,pbad,parg;string pm,ptime;
 while(prior>>pe>>pu>>pd>>pr>>pbad>>pm>>parg>>ptime){req(pe>=0&&pe<E&&priorArg[pe]<0&&up[pe]==pu&&dn[pe]==pd&&pr==100000&&pbad==0,"prior rows");priorMargin[pe]=pm;priorArg[pe]=parg;}
 for(int x:priorArg)req(x>=0,"prior complete");
 vector<int> order={lookup[3][nd==2?3:7],lookup[10][nd==2?5:21]};for(e=0;e<E;e++)if(e!=order[0]&&e!=order[1])order.push_back(e);req(order[0]>=0&&order[1]>=0,"preflight masks");
 cout<<"e\tup\tdn\trows\tbad\tminimum_margin\tmargin_argmin\tratio_rr\tratio_den\tratio_argmin\tratio_tick\tseconds\n";
 double maxfirst=0;LL total=0;LL simultaneous=0,tailrows=0;
 for(int it=0;it<E;it++){guard();e=order[it];double s=secs();int de=0;for(int i=0;i<K;i++){int n=occ[e][i];req(W[i]*(5-2*n)>0,"tail slope");de+=16*W[i]*n*n/5+(n==1?D[i]:0);}
 I mn=I(1)<<126, bestTick=I(1)<<126, br=0, bd=1;int arg=-1,barg=-1,bad=0;int off=e*P;
 for(int m=0;m<100000;m++){auto&a=all[m];LL v=q[off+a.j];I rr=I(2)*(de+a.ph)*v;for(auto [h,t]:hops[e])rr-=I(2)*t*q[h*P+a.j];
  for(int i=0;i<K;i++)if(occ[e][i]){int n=a.a[i];I u=n<8?q[off+a.j+ST[i]]:I(2)*v;I d=n==0?0:n<=8?I(2)*n*q[off+a.j-ST[i]]:I(n)*v;rr-=I(4)*W[i]*occ[e][i]*(2*u+d);}
  I den=I(2)*S*v;req(rr>-RMAX&&rr<RMAX&&den>0&&den<=DENMAX,"row arithmetic bound");I margin=1000*rr+287*den;if(margin<0)bad++;if(margin<mn){mn=margin;arg=m;}
  I tick=floorq(Q*rr,den); // compare exact widened ratios on ties only, never compare truncated negatives
  if(tick<bestTick||(tick==bestTick&&fracless(rr,den,br,bd))){bestTick=tick;br=rr;bd=den;barg=m;}
  // Exact tail increment of rr/den for each farther dimension at m_i=9: q retained, rr += 2 W_i (5-2 n_i) q.
  if(find(a.a.begin(),a.a.end(),9)!=a.a.end())tailrows++;
  for(int i=0;i<K;i++)if(a.a[i]==9){I dr=I(2)*5*W[i]*v-I(4)*W[i]*occ[e][i]*v;req(dr==I(2)*W[i]*(5-2*occ[e][i])*v&&dr>0,"tail increment");simultaneous++;}
 }
 req(bad==0&&str(mn)==priorMargin[e]&&arg==priorArg[e],"prior scalar mismatch");req(barg>=0&&bestTick==floorq(Q*br,bd)&&bestTick>=-574000000000LL,"ratio gate");
 req(bestTick>=-((I(1)<<62)/504)&&bestTick<=((I(1)<<62)/504),"DP int64 range");
 double dt=secs()-s;total+=100000;
 cout<<e<<'\t'<<up[e]<<'\t'<<dn[e]<<"\t100000\t"<<bad<<'\t'<<str(mn)<<'\t'<<arg<<'\t'<<str(br)<<'\t'<<str(bd)<<'\t'<<barg<<'\t'<<str(bestTick)<<'\t'<<setprecision(17)<<dt<<endl;
 if(it<2)maxfirst=max(maxfirst,dt);if(it==1){double forecast=secs()+2*maxfirst*98+120;cerr<<"first exact forecast "<<forecast<<" remaining budget "<<limit<<endl;req(forecast<limit,"preflight forecast");}}
 req(total==10000000&&simultaneous==5000000&&tailrows==4095100,"row/tail count");cerr<<"complete "<<total<<" exact rows, "<<simultaneous<<" farther-axis checks, "<<tailrows<<" simultaneous-tail rows, CAR "<<edges<<" qmin "<<qmin<<" qmax "<<qmax<<endl;return 0;
}catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}}
