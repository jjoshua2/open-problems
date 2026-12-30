#include <bits/stdc++.h>
#include <gmpxx.h>
#include <omp.h>
using namespace std;using U=uint64_t;using I=int64_t;using X=__int128_t;using W=__uint128_t;using I32=uint32_t;using Z=mpz_class;using F=mpq_class;
constexpr int C=440;constexpr I D=16777216,ks[3]={D,-33250099,-27696809};constexpr U CAP=2350000000ULL;
struct Perm{array<uint8_t,16>p;};
struct Hop{int a,j,k;};struct E{int rep;vector<int>torep;vector<Hop>hops;};
array<E,65536> sym;vector<int> reps;array<Perm,32> perm;
vector<U> tuples;vector<uint8_t>rankv,supp;vector<uint64_t> wt;
vector<array<I32,32>> tr;unordered_map<U,I32> lookup;array<I32,9> off{};
I fac[8];I Jden,maxJW;I jw[8][8][8][8];I32 repidx[65536];
double now(){timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
U choose(int a,int b){if(a<b||b<0)return 0;U v=1;for(int j=1;j<=b;j++)v=v*(a-j+1)/j;return v;}
int pop(int m){return __builtin_popcount((unsigned)m);}
U permute(U t,Perm const&p){U v=0;for(int i=0;i<16;i++)v|=((t>>(3*i))&7)<<(3*p.p[i]);return v;}
void init(){
 int z=0;for(int s:{1,-1})for(int a=0;a<16;a++){auto &p=perm[z++];for(int i=0;i<16;i++)p.p[i]=(a+s*i+16)%16;}
 U nh=0;for(int m=0;m<65536;m++)if(pop(m)==8){
 array<int,32> ms{};int r=65536;
 for(int g=0;g<32;g++){int t=0;for(int j=0;j<16;j++)if(m>>j&1)t|=1<<perm[g].p[j];ms[g]=t;r=min(r,t);}
 E &e=sym[m];e.rep=r;for(int g=0;g<32;g++)if(ms[g]==r)e.torep.push_back(g);
 if(m==r){repidx[m]=reps.size();reps.push_back(m);}
 for(int j=0;j<16;j++)if(m>>j&1)for(int d:{-1,1}){int k=(j+d+16)%16;if(m>>k&1)continue;int tmp=m^(1<<j);int seam=abs(j-k)==15;int sign=pop(m&((1<<j)-1))+pop(tmp&((1<<k)-1))+seam;assert(!(sign&1));e.hops.push_back({tmp|(1<<k),j,k});nh++;}
 }
 assert(reps.size()==C&&nh==109824);
 for(int m=0;m<65536;m++)if(pop(m)==8)for(auto a:sym[m].hops)assert(any_of(sym[a.a].hops.begin(),sym[a.a].hops.end(),[&](auto b){return b.a==m&&b.j==a.k&&b.k==a.j;}));
 fac[0]=1;for(int i=1;i<=7;i++)fac[i]=i*fac[i-1];
 for(int r=0;r<=7;r++){off[r]=tuples.size();auto rec=[&](auto self,int i,int left,U t,int nz)->void{if(i==15){int s=nz+(left>0);if(r==7&&s>5)return;t|=U(left)<<45;assert(lookup.emplace(t,tuples.size()).second);tuples.push_back(t);rankv.push_back(r);supp.push_back(s);uint64_t a=5040;for(int j=0;j<16;j++){int k=(t>>(3*j))&7;assert(a%fac[k]==0);a/=fac[k];}wt.push_back(a);return;}for(int j=0;j<=left;j++)self(self,i+1,left-j,t|(U(j)<<(3*i)),nz+(j>0));};rec(rec,0,r,0,0);}
 off[8]=tuples.size();assert(off[7]==74613&&off[8]==185669);
 tr.resize(tuples.size());for(size_t i=0;i<tuples.size();i++)for(int g=0;g<32;g++)tr[i][g]=lookup.at(permute(tuples[i],perm[g]));
}
int orbit(int j,int idx){int m=reps[idx],eq=0;U t=tuples[j];for(int g:sym[m].torep){U v=tuples[tr[j][g]];if(v<t)return 0;eq+=v==t;}assert(eq&&32%eq==0);return 32/eq;}
size_t slot(int m,int j){int best=-1;for(int g:sym[m].torep){int k=tr[j][g];if(best<0||tuples[k]<tuples[best])best=k;}assert(best>=0);return size_t(best)*C+repidx[sym[m].rep];}
F powq(F x,int n){F y(1);for(int j=0;j<n;j++)y*=x;return y;}
Z big(X v){bool neg=v<0;W x=neg?-W(v):W(v);U a[2]={U(x),U(x>>64)};Z z;mpz_import(z.get_mpz_t(),2,-1,8,0,0,a);return neg?-z:z;}
void overlaps(){
 F p[2][8][8];Z l(1);
 for(int si=0;si<2;si++){F d=F(si?3:-3,4);for(int r=0;r<=7;r++)for(int s=0;s<=7;s++){F a(0);for(int k=0;k<=min(r,s);k++)a+=powq(d,r-k)*powq(-d,s-k)/F(fac[k]*fac[r-k]*fac[s-k]);a*=fac[r];a.canonicalize();p[si][r][s]=a;}}
 for(int si=0;si<2;si++)for(int r=0;r<=7;r++)for(int s=0;s<=7;s++)assert(p[si][r][s]/fac[r]==p[1-si][s][r]/fac[s]);
 for(int a=0;a<=7;a++)for(int b=0;b<=7-a;b++)for(int c=0;c<=7;c++)for(int d=0;d<=7-c;d++){F v=p[0][a][c]*p[1][b][d];v.canonicalize();mpz_lcm(l.get_mpz_t(),l.get_mpz_t(),v.get_den().get_mpz_t());}
 assert(l.fits_slong_p()&&l>0);Jden=l.get_si();maxJW=0;
 for(int a=0;a<=7;a++)for(int b=0;b<=7-a;b++)for(int c=0;c<=7;c++)for(int d=0;d<=7-c;d++){F v=p[0][a][c]*p[1][b][d]*l;v.canonicalize();assert(v.get_den()==1&&v.get_num().fits_slong_p());jw[a][b][c][d]=v.get_num().get_si();assert(jw[a][b][c][d]!=LLONG_MIN);maxJW=max(maxJW,I(abs(jw[a][b][c][d])));}
 Z bound=Z(4)*16*36*maxJW*Z("10000000000000");assert(bound<(Z(1)<<125));assert(Jden==150323855360LL&&maxJW==1168873614720LL);
 ofstream f("overlaps.json");f<<"{\"J\":"<<Jden<<",\"maxJW\":"<<maxJW<<",\"bound\":\""<<bound<<"\"}\n";
 cerr<<"Exact product denominator "<<Jden<<" maxJW "<<maxJW<<" guard "<<bound<<"\n";
}
struct Count{U hop=0,phon=0,phop=0,pphon=0,dup=0,self=0,zero=0,rows=0,expanded=0;void join(Count c){hop+=c.hop;phon+=c.phon;phop+=c.phop;pphon+=c.pphon;dup+=c.dup;self+=c.self;zero+=c.zero;rows+=c.rows;expanded+=c.expanded;}};
int paircount(int s,int j){int u=7-s;if(u==0)return j<=5;return (j<=4?2:0)+(j<=3?u-1:0);}
array<Count,3> preflight(){
 array<Count,3> c{};array<U,8> rows{},expanded{};auto ts=now();
 for(size_t t=0;t<tuples.size();t++)for(int i=0;i<C;i++){int o=orbit(t,i);if(!o)continue;int r=rankv[t],m=reps[i],nz=supp[t];U v=tuples[t];rows[r]++;expanded[r]+=o;
 if(r<7){auto &p=c[0];p.rows++;p.expanded+=o;int n=r==6?(nz<=4?16:nz==5?nz:0):0;p.phon+=n;p.pphon+=U(n)*o;
 for(auto h:sym[m].hops){int a=(v>>(3*h.j))&7,b=(v>>(3*h.k))&7,s=r-a-b,j=nz-(a!=0)-(b!=0);int n=paircount(s,j);p.hop+=n;p.phop+=U(n)*o;}
 }else{auto &p=c[1];auto &q=c[2];p.rows++;q.rows++;p.expanded+=o;q.expanded+=o;p.phon+=nz;p.pphon+=U(nz)*o;
 for(auto h:sym[m].hops){int a=(v>>(3*h.j))&7,b=(v>>(3*h.k))&7,s=r-a-b,j=nz-(a!=0)-(b!=0);int n=choose(8-s,2),k=paircount(s,j);p.hop+=n;p.phop+=U(n)*o;q.hop+=k;q.phop+=U(k)*o;}}
 }
 for(int r=0;r<=6;r++)assert(expanded[r]==12870*choose(15+r,15));assert(expanded[7]==12870ULL*111056);
 U total=0;for(int i=0;i<3;i++){auto p=c[i];assert(p.phop==(i==2?21549445632ULL:17589411840ULL)&&p.pphon==(i==2?0:6433146720ULL));total+=p.hop+p.phon;}
 ofstream f("preflight.json");f<<"{\"links\":"<<total<<",\"seconds\":"<<setprecision(17)<<now()-ts<<",\"parts\":[";for(int i=0;i<3;i++){if(i)f<<",";auto p=c[i];f<<"{\"hop\":"<<p.hop<<",\"phon\":"<<p.phon<<",\"phop\":"<<p.phop<<",\"pphon\":"<<p.pphon<<",\"rows\":"<<p.rows<<",\"expanded\":"<<p.expanded<<"}";}f<<"],\"ranks\":[";for(int r=0;r<=7;r++){if(r)f<<",";f<<"{\"rows\":"<<rows[r]<<",\"expanded\":"<<expanded[r]<<"}";}f<<"]}\n";f.close();cerr<<"Preflight "<<total<<" raw links "<<rows[7]<<" selected reps "<<now()-ts<<"s\n";if(total>CAP)exit(3);return c;
}
struct Act{X v0=0,v1=0;};
struct Moment{Z norm=0,m0=0,m1=0;void add(U w,I u,Act a){Z v=Z(w)*u;norm+=v*u;m0+=v*big(a.v0);m1+=v*big(a.v1);}void join(Moment const&o){norm+=o.norm;m0+=o.m0;m1+=o.m1;}};
int branch(int r){return r<=4?0:r==5?1:2;}
vector<I> q;
array<Act,3> action(int t,int ii,int o,int p,Count &c){
 int m=reps[ii],r=rankv[t],nz=supp[t];U v=tuples[t];size_t s=size_t(t)*C+ii;array<Act,3>a{};array<size_t,620> targets{};size_t nt=0;
 auto edge=[&](int mm,U u,int targetr,int kind,I x){auto it=lookup.find(u);assert(it!=lookup.end());size_t k=slot(mm,it->second);assert(k<q.size()&&q[k]!=LLONG_MIN);int b=p==1?branch(targetr):0;I val=q[k];assert(nt<targets.size());targets[nt++]=k;c.self+=k==s;if(kind){a[b].v1-=X(4)*x*val;c.hop++;c.phop+=o;c.zero+=(x==0);}else{a[b].v0+=X(x)*val;c.phon++;c.pphon+=o;}};
 if(p==2)a[0].v0=X(2)*(4*r-63)*q[s];
 if(p==1)for(int h=0;h<16;h++){int n=(v>>(3*h))&7,sg=m>>h&1?-3:3;if(n)edge(m,v-(1ULL<<(3*h)),6,0,sg*n);}
 if(p==0&&r==6)for(int h=0;h<16;h++){int n=(v>>(3*h))&7,sg=m>>h&1?-3:3;if(nz<=4||(nz==5&&n))edge(m,v+(1ULL<<(3*h)),7,0,sg);}
 for(auto h:sym[m].hops){int ri=(v>>(3*h.j))&7,rj=(v>>(3*h.k))&7,spect=r-ri-rj,js=nz-(ri!=0)-(rj!=0);U base=v&~((7ULL<<(3*h.j))|(7ULL<<(3*h.k)));
  int high=p==1?6:7,low=p==1?0:7;
  for(int x=0;x<=high-spect;x++)for(int y=max(0,low-spect-x);y<=high-spect-x;y++){int rr=spect+x+y;if(rr==7&&js+(x>0)+(y>0)>5)continue;U u=base|(U(x)<<(3*h.j))|(U(y)<<(3*h.k));edge(h.a,u,rr,1,jw[ri][rj][x][y]);}
 }
 sort(targets.begin(),targets.begin()+nt);for(size_t j=1;j<nt;j++)c.dup+=targets[j]==targets[j-1];c.rows++;c.expanded+=o;
 X bound=X(4)*16*36*maxJW*10000000000000LL;for(auto z:a)assert(z.v1>=-bound&&z.v1<=bound&&z.v0>-(X(1)<<62)&&z.v0<(X(1)<<62));return a;
}
void load(){
 q.assign(tuples.size()*C,LLONG_MIN);
 const char* files[]={"../ap16_partial_displacement_m4/q.tsv","../ap16_partial_displacement_rank5/B.tsv","../ap16_partial_displacement_rank6/B6.tsv"};
 int low[]={0,5,6},high[]={5,6,7};U nr[]={1950974,6237090,21830340};
 for(int b=0;b<3;b++){ifstream f(files[b]);U n=0;for(int t=off[low[b]];t<(int)off[high[b]];t++)for(int i=0;i<C;i++)if(orbit(t,i)){U k;I v;assert(f>>k>>v);assert(k==((U(reps[i])<<48)|tuples[t])&&abs(v)<=1000000000000LL);q[size_t(t)*C+i]=v;n++;}U k;assert(!(f>>k)&&n==nr[b]);}
}
I roundB(array<Act,3>a,Z zn,Z dd){Z x0=0,x1=0;for(int j=0;j<3;j++){x0+=ks[j]*big(a[j].v0);x1+=ks[j]*big(a[j].v1);}Z x=x0*(dd/2)+x1*zn,d=dd*64*D;bool neg=x<0;if(neg)x=-x;Z v=(2*x+d)/(2*d);assert(v<=Z("10000000000000"));return neg?-v.get_si():v.get_si();}
void check(Count a,Count b){assert(a.hop==b.hop&&a.phon==b.phon&&a.phop==b.phop&&a.pphon==b.pphon&&a.rows==b.rows&&a.expanded==b.expanded);}
void cm(ofstream &f,Count a){f<<"{\"hop\":"<<a.hop<<",\"phon\":"<<a.phon<<",\"phop\":"<<a.phop<<",\"pphon\":"<<a.pphon<<",\"dup\":"<<a.dup<<",\"self\":"<<a.self<<",\"zero\":"<<a.zero<<",\"rows\":"<<a.rows<<",\"expanded\":"<<a.expanded<<"}";}
void mm(ofstream&f,Moment const&m){f<<"{\"N\":\""<<m.norm<<"\",\"M0\":\""<<m.m0<<"\",\"M1\":\""<<m.m1<<"\"}";}
int main(){
 omp_set_dynamic(0);omp_set_num_threads(2);init();overlaps();auto census=preflight();load();Z zn;ifstream zf("zhat.txt");assert(zf>>zn&&zn>0&&zn<(Z(1)<<48));Z dd=(Z(1)<<48)*Jden;
 Count cs[3][2];Moment cross[2][3],rev[2][3],self[2];
 // fixed first 65536 canonical rows, enumerate in canonical order
 vector<pair<int,int>> first;size_t endslot=0;for(size_t s=size_t(off[7])*C;s<q.size()&&first.size()<65536;s++){int t=s/C,i=s%C;if(orbit(t,i)){first.push_back({t,i});}endslot=s+1;}assert(first.size()==65536);double ts=now();
 #pragma omp parallel for schedule(static)
 for(size_t h=0;h<first.size();h++){int id=omp_get_thread_num(),t=first[h].first,i=first[h].second,o=orbit(t,i);auto a=action(t,i,o,1,cs[1][id]);I u=roundB(a,zn,dd);q[size_t(t)*C+i]=u;for(int j=0;j<3;j++)cross[id][j].add(wt[t]*o,u,a[j]);}
 double dt=now()-ts,forecast=2*dt*double(census[1].rows)/65536*3+120,remain=stod(getenv("DEADLINE_MONOTONIC"))-now();ofstream fo("forecast.json");fo<<"{\"seconds\":"<<setprecision(17)<<dt<<",\"forecast\":"<<forecast<<",\"remaining\":"<<remain<<"}\n";fo.close();cerr<<"Forecast "<<forecast<<" remain "<<remain<<"\n";if(forecast>=remain)return 3;
 #pragma omp parallel for schedule(static)
 for(size_t s=endslot;s<q.size();s++){int t=s/C,i=s%C,id=omp_get_thread_num(),o=orbit(t,i);if(!o)continue;auto a=action(t,i,o,1,cs[1][id]);I u=roundB(a,zn,dd);q[s]=u;for(int j=0;j<3;j++)cross[id][j].add(wt[t]*o,u,a[j]);}
 cs[1][0].join(cs[1][1]);check(cs[1][0],census[1]);for(int j=0;j<3;j++)cross[0][j].join(cross[1][j]);ofstream f("B7.tsv");for(size_t s=size_t(off[7])*C;s<q.size();s++){int t=s/C,i=s%C;if(!orbit(t,i))continue;assert(q[s]!=LLONG_MIN);f<<((U(reps[i])<<48)|tuples[t])<<" "<<q[s]<<"\n";}f.close();assert(system("sha256sum B7.tsv > B7.sha256")==0);cerr<<"Frozen B7 "<<census[1].rows<<" rows\n";
 #pragma omp parallel for schedule(static)
 for(size_t s=0;s<size_t(off[7])*C;s++){int t=s/C,i=s%C,id=omp_get_thread_num(),o=orbit(t,i);if(!o)continue;auto a=action(t,i,o,0,cs[0][id]);rev[id][branch(rankv[t])].add(wt[t]*o,q[s],a[0]);}
 #pragma omp parallel for schedule(static)
 for(size_t s=size_t(off[7])*C;s<q.size();s++){int t=s/C,i=s%C,id=omp_get_thread_num(),o=orbit(t,i);if(!o)continue;auto a=action(t,i,o,2,cs[2][id]);self[id].add(wt[t]*o,q[s],a[0]);}
 for(int p:{0,2}){cs[p][0].join(cs[p][1]);check(cs[p][0],census[p]);}self[0].join(self[1]);
 for(int j=0;j<3;j++){rev[0][j].join(rev[1][j]);assert(rev[0][j].m0==cross[0][j].m0&&rev[0][j].m1==cross[0][j].m1&&cross[0][j].norm==self[0].norm);}assert(self[0].norm>0);
 ofstream mf("moments.json");mf<<"{\"J\":"<<Jden<<",\"cross\":[";for(int j=0;j<3;j++){if(j)mf<<",";mm(mf,cross[0][j]);}mf<<"],\"reverse\":[";for(int j=0;j<3;j++){if(j)mf<<",";mm(mf,rev[0][j]);}mf<<"],\"self\":";mm(mf,self[0]);mf<<"}\n";mf.close();
 ofstream cf("counts.json");cf<<"[";for(int j=0;j<3;j++){if(j)cf<<",";cm(cf,cs[j][0]);}cf<<"]\n";cf.close();cerr<<"Full selected split exact cross/self PASS\n";
}
