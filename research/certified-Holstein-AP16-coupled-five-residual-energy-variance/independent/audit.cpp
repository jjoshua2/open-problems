#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/sha.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128_t;using W=__uint128_t;using Tuple=array<int,16>;
constexpr I D=65536,K5=-1177;constexpr int C=440;
vector<Tuple> ns;vector<int> ranks;vector<I> metric0;unordered_map<U,int> lookup;U power9[16];I fact[9];
U key(Tuple const&t){U z=0;for(int i=0;i<16;i++)z+=power9[i]*t[i];return z;}
void tuples(Tuple&t,int at,int left,int r){if(at==15){t[at]=left;U k=key(t);assert(lookup.emplace(k,ns.size()).second);ns.push_back(t);ranks.push_back(r);I w=fact[8];for(auto v:t){assert(w%fact[v]==0);w/=fact[v];}metric0.push_back(w);return;}for(int x=0;x<=left;x++){t[at]=x;tuples(t,at+1,left-x,r);}}
string fmt(X x){if(x<0)return "-"+fmt(-x);if(!x)return "0";string s;while(x){s.push_back('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
X mag(X x){return x<0?-x:x;}
mpz_class tobig(X x){bool neg=x<0;W a=neg?-W(x):W(x);uint64_t z[2]={uint64_t(a),uint64_t(a>>64)};mpz_class b;mpz_import(b.get_mpz_t(),2,-1,8,0,0,z);return neg?-b:b;}
X frombig(const mpz_class&x){mpz_class a=abs(x);assert(mpz_sizeinbase(a.get_mpz_t(),2)<120);uint64_t z[2]={0,0};size_t n=0;mpz_export(z,&n,-1,8,0,0,a.get_mpz_t());assert(n<=2);X v=X((W(z[1])<<64)|z[0]);return x<0?-v:v;}
I to64(X x){assert(x>LLONG_MIN&&x<=LLONG_MAX);return I(x);}
struct HashStream{SHA256_CTX ctx;string buf="[";bool first=true;HashStream(){SHA256_Init(&ctx);buf.reserve(1<<20);}void add(X v){if(!first)buf+=',';first=false;buf+='"';buf+=fmt(v);buf+='"';if(buf.size()>=(1<<20)){SHA256_Update(&ctx,buf.data(),buf.size());buf.clear();}}string finish(){buf+=']';SHA256_Update(&ctx,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&ctx);string s;const char*d="0123456789abcdef";for(int i=0;i<32;i++){s+=d[h[i]>>4];s+=d[h[i]&15];}return s;}};
mpz_class roundaway(const mpz_class&a,const mpz_class&b){assert(b>0);mpz_class x=abs(a),q=x/b,r=x%b;if(2*r>=b)q+=1;if(a<0)q=-q;assert(2*abs(q*b-a)<=b);return q;}
constexpr X XSENT=-(X(1)<<126);
int main(){
 for(int i=0;i<16;i++)power9[i]=i?9*power9[i-1]:1;
 fact[0]=1;for(int i=1;i<=8;i++)fact[i]=fact[i-1]*i;
 Tuple t{};array<int,9>off{};for(int r=0;r<=7;r++){off[r]=ns.size();tuples(t,0,r,r);}off[8]=ns.size();
 int n7=off[8],n6=off[7],n5=off[6];assert(n6==74613&&n5==20349&&off[5]==4845&&off[4]==969&&off[3]==153);
 vector<int> masks,canon;array<int,65536> mi{};mi.fill(-1);for(int m=0;m<65536;m++)if(__builtin_popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
 // Independent base9 ordinal, D16 literal action. Opposite order from author group enumeration.
 vector<Tuple> perms;for(int s:{-1,1})for(int r=0;r<16;r++){Tuple p;for(int i=0;i<16;i++)p[i]=(r+s*i+16)%16;perms.push_back(p);}
 vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];assert(mi[m]>=0);pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==C);
 vector<vector<int>> stabs;vector<int> cind(masks.size(),-1);for(int ii=0;ii<C;ii++){int a=canon[ii];cind[a]=ii;vector<int>s;for(int g=0;g<32;g++)if(pm[a][g]==a)s.push_back(g);stabs.push_back(s);}
 vector<vector<int>> torep(masks.size());vector<int> repindex(masks.size());for(int a=0;a<(int)masks.size();a++){int b=*min_element(pm[a].begin(),pm[a].end());repindex[a]=cind[b];assert(repindex[a]>=0);for(int g=0;g<32;g++)if(pm[a][g]==b)torep[a].push_back(g);}
 vector<U> tk(n7);for(int j=0;j<n7;j++)tk[j]=key(ns[j]);
 vector<array<int,32>> tr(n7);for(int j=0;j<n7;j++)for(int g=0;g<32;g++){U v=0;for(int i=0;i<16;i++)v+=power9[perms[g][i]]*ns[j][i];tr[j][g]=lookup.at(v);}
 auto repSlot=[&](int a,int j){assert(j>=0&&j<n7);int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}assert(best>=0);return pair<int,int>(best,repindex[a]);};
 auto orbit=[&](int j,int ii)->int{int eq=0;for(int g:stabs[ii]){U v=tk[tr[j][g]];if(v<tk[j])return 0;eq+=v==tk[j];}assert(eq>0&&32%eq==0);return 32/eq;};
 array<uint64_t,8> rows{},expanded{};for(int j=0;j<n7;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(o){rows[ranks[j]]++;expanded[ranks[j]]+=o;}}
 uint64_t tot5=0,tot6=0;for(int r=0;r<=7;r++){assert(expanded[r]==12870ULL*(off[r+1]-off[r]));if(r<=6)tot6+=rows[r];if(r<=5)tot5+=rows[r];cout<<"rank "<<r<<" reps "<<rows[r]<<" expanded "<<expanded[r]<<endl;}
 assert(tot5==8188064&&tot6==30018404&&rows[3]==328500&&rows[4]==1560534&&rows[5]==6237090&&rows[6]==21830340);
 // Every explicit physical CAR hop, including AP seam; independent remove/insert parity + between parity cross-check.
 vector<vector<int>> hops(masks.size());uint64_t nh=0;for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int seam=abs(i-j)==15;int tmp=m^(1<<i);int par=__builtin_popcount((unsigned)(m&((1<<i)-1)))+__builtin_popcount((unsigned)(tmp&((1<<j)-1)))+seam;int other=seam;for(int k=min(i,j)+1;k<max(i,j);k++)other+=(m>>k)&1;assert(!(par&1)&&((par&1)==(other&1)));hops[a].push_back(mi[tmp|(1<<j)]);nh++;}}}assert(nh==109824);cout<<"explicit signed hops "<<nh<<endl;
 vector<array<int,16>> up(n7),dn(n7);for(int j=0;j<n7;j++)for(int h=0;h<16;h++){dn[j][h]=ns[j][h]?lookup.at(tk[j]-power9[h]):-1;up[j][h]=ranks[j]<7?lookup.at(tk[j]+power9[h]):-1;}
 // Direct compact q5 using original value serialization ordering independent of author bank6.
 vector<I> q5((size_t)n5*C,LLONG_MIN);ifstream qin("/tmp/ap16_center_m5/q5.json");assert(qin);char ch;string s;uint64_t nread=0;I peak=0;
 for(int j=0;j<n5;j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  while(qin.get(ch)&&ch!='"'){}assert(qin&&ch=='"');getline(qin,s,'"');I v=stoll(s);assert(v>=-1000000000000LL&&v<=1000000000000LL);peak=max(peak,abs(v));q5[(size_t)j*C+ii]=v;nread++;
 }while(qin.get(ch))assert(ch!='"');assert(nread==tot5&&peak>0);cout<<"q5 compressed count "<<nread<<" peak "<<peak<<endl;
 auto get5=[&](int a,int j)->X{if(j<0||j>=n5)return 0;auto [k,ii]=repSlot(a,j);I v=q5[(size_t)k*C+ii];assert(v!=LLONG_MIN);return v;};
 auto action=[&](auto&& get,int a,int j,int low,int high)->X{
  int r=ranks[j],m=masks[a];X z=0;
  if(r>=low&&r<=high){z=(4*r-36)*get(a,j);for(int b:hops[a])z-=4*get(b,j);}
  if(r-1>=low&&r-1<=high)for(int h=0;h<16;h++)if(dn[j][h]>=0){int sign=(m>>h&1)?-3:3;z+=X(sign)*ns[j][h]*get(a,dn[j][h]);}
  if(r+1>=low&&r+1<=high)for(int h=0;h<16;h++)if(up[j][h]>=0){int sign=(m>>h&1)?-3:3;z+=X(sign)*get(a,up[j][h]);}
  return z;
 };
 vector<I> base((size_t)n6*C,LLONG_MIN);HashStream basehash;uint64_t basecount=0;I basepeak=0;X aqpeak=0;
 for(int j=0;j<n6;j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  int a=canon[ii];X aq=action(get5,a,j,0,5);aqpeak=max(aqpeak,mag(aq));X v=-32204*get5(a,j)-1086*aq;I w=to64(v);base[(size_t)j*C+ii]=w;basehash.add(v);basepeak=max(basepeak,abs(w));basecount++;
 }
 assert(basecount==tot6);string qsha=basehash.finish();cout<<"independently gathered Aq5 and qprime rows "<<basecount<<" aq peak "<<fmt(aqpeak)<<" qprime peak "<<basepeak<<" SHA "<<qsha<<endl;
 assert(qsha=="92f317eeeaaad3a98efccf0e3a017c9401b91cf1e35ac525c25b22d10deb845e");vector<I>().swap(q5);
 auto getbase=[&](int a,int j)->X{if(j<0||j>=n6)return 0;auto[k,ii]=repSlot(a,j);I v=base[(size_t)k*C+ii];assert(v!=LLONG_MIN);return v;};
 struct Receipt {mpz_class raw=0,err=0,weight=0,g1=0,g2=0,h1=0;I max=0;uint64_t count=0;string sha;};
 struct Control{mpz_class raw,err,weight,g1,g2,h1;I max;string sha;};
 ifstream pin("controls.txt");mpz_class N[4],M[4],S[4];for(int k=0;k<4;k++)assert(pin>>N[k]>>M[k]>>S[k]);
 array<Control,8> bc;for(int r:{5,7,6})assert(pin>>bc[r].raw>>bc[r].err>>bc[r].weight>>bc[r].g1>>bc[r].g2>>bc[r].h1>>bc[r].max>>bc[r].sha);
 for(int r:{3,4})assert(pin>>bc[r].raw>>bc[r].err>>bc[r].weight>>bc[r].max>>bc[r].sha);
 array<uint64_t,2> adr;array<mpz_class,2> adn;for(int k=0;k<2;k++)assert(pin>>adr[k]>>adn[k]);
 array<mpz_class,7> ctrl6;for(auto&x:ctrl6)assert(pin>>x);
 array<array<mpz_class,3>,3> oldG,oldT;for(auto&row:oldG)for(auto&x:row)assert(pin>>x);for(auto&row:oldT)for(auto&x:row)assert(pin>>x);
 auto checkrec=[&](Receipt const&r,int k,bool gh=true){auto&p=bc[k];assert(r.raw==p.raw&&r.err==p.err&&r.weight==p.weight&&r.max==p.max&&r.sha==p.sha&&r.count==rows[k]);if(gh)assert(r.g1==p.g1&&r.g2==p.g2&&r.h1==p.h1);};
 auto wgt=[&](int j,int ii)->I{int o=orbit(j,ii);assert(o);return o*metric0[j];};
 auto en=[&](int r,auto fn){for(int j=off[r];j<off[r+1];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii))fn(j,ii,canon[ii],wgt(j,ii));};
 auto makebank=[&](int r){return vector<I>((size_t)(off[r+1]-off[r])*C,LLONG_MIN);};
 auto getbank=[&](vector<I>const&b,int r,int a,int j)->X{if(j<off[r]||j>=off[r+1])return 0;auto[k,ii]=repSlot(a,j);I v=b[(size_t)(k-off[r])*C+ii];assert(v!=LLONG_MIN);return v;};
 auto setbank=[&](vector<I>&b,int r,int j,int ii,I v){size_t k=(size_t)(j-off[r])*C+ii;assert(b[k]==LLONG_MIN);b[k]=v;};
 auto convert=[&](mpz_class const& x){return to64(frombig(x));};
 array<Receipt,8> rec;
 auto b5=makebank(5);auto B5=[&](int a,int j){return getbank(b5,5,a,j);};HashStream h5;
 en(5,[&](int j,int ii,int a,I w){X av=action(getbase,a,j,0,6),q=getbase(a,j);mpz_class aa=tobig(av),qq=tobig(q),raw=N[0]*aa-M[0]*qq,b=roundaway(raw,N[0]),err=N[0]*b-raw;I v=convert(b);setbank(b5,5,j,ii,v);h5.add(v);auto&r=rec[5];r.count++;r.max=max(r.max,abs(v));r.raw+=w*raw*raw;r.err+=w*err*err;r.weight+=w;r.g1+=w*qq*b;r.g2+=w*b*b;r.h1+=w*b*aa;});
 rec[5].sha=h5.finish();checkrec(rec[5],5);cout<<"B5 complete "<<rec[5].sha<<endl;
 auto c3=makebank(3),c4=makebank(4);
 auto C3=[&](int a,int j){return getbank(c3,3,a,j);};auto C4=[&](int a,int j){return getbank(c4,4,a,j);};
 for(int r:{3,4}){HashStream hh;mpz_class g0=0,g2=0,h0=0;auto& b=r==3?c3:c4;auto& z=rec[r];mpz_class den=N[3]*D;
 en(r,[&](int j,int ii,int a,I w){X y=X(D)*action(getbase,a,j,0,6)-1177*action(B5,a,j,5,5),q=X(D)*getbase(a,j);mpz_class yy=tobig(y),qq=tobig(q),raw=N[3]*yy-M[3]*qq,v=roundaway(raw,den),err=den*v-raw;I x=convert(v);setbank(b,r,j,ii,x);hh.add(x);z.count++;z.max=max(z.max,abs(x));z.raw+=w*raw*raw;z.err+=w*err*err;z.weight+=w;g0+=w*qq*v;g2+=w*v*v;h0+=w*yy*v;});z.sha=hh.finish();checkrec(z,r,false);assert(g0==oldG[0][r-2]&&g2==oldG[r-2][r-2]&&h0==oldT[0][r-2]);cout<<"C"<<r<<" complete "<<z.sha<<endl;}
 // Independent sparse source-orbit scatter in base9 chart (rank6/7 only).
 unordered_map<size_t,X> reach;reach.reserve(900000);unordered_map<size_t,I> delta,ad;delta.reserve(70000);ad.reserve(900000);
 auto ind=[&](int a,int j){auto[k,ii]=repSlot(a,j);return (size_t)k*C+ii;};
 ifstream ds("/tmp/ap16_m6_selected/delta.json"),fs("/tmp/ap16_m6_selected/selection.tsv");string line;getline(fs,line);char delta_ch;string vstr;uint64_t cnt=0;
 while(ds.get(delta_ch))if(delta_ch=='"'){getline(ds,vstr,'"');I v=stoll(vstr);U packed;string vv,ww,score;assert(fs>>packed>>vv>>ww>>score);int a=mi[packed>>48];Tuple t{};for(int h=0;h<16;h++)t[h]=(packed>>(3*h))&7;int j=lookup.at(key(t));assert(ranks[j]==7&&cind[a]>=0);size_t k=ind(a,j);assert(k==(size_t)j*C+cind[a]&&delta.emplace(k,v).second);int wi=orbit(j,cind[a]),m=masks[a];assert(wi>0);reach[k]+=X(wi)*(-8)*v;for(int b:hops[a])reach[ind(b,j)]+=X(wi)*(-4)*v;for(int h=0;h<16;h++)if(dn[j][h]>=0){int sign=(m>>h&1)?-3:3;reach[ind(a,dn[j][h])]+=X(wi)*sign*v;}cnt++;}
 assert(cnt==65536&&!(fs>>line));array<uint64_t,2> ct{};array<mpz_class,2> sq{};for(auto [k,x]:reach){int j=k/C,ii=k%C,r=ranks[j],wi=orbit(j,ii);assert(wi&&r>=6&&r<=7&&x%wi==0);I v=to64(x/wi);ct[r-6]++;sq[r-6]+=mpz_class(wgt(j,ii))*v*v;if(v)assert(ad.emplace(k,v).second);}assert(ct==adr&&sq==adn);unordered_map<size_t,X>().swap(reach);cout<<"sparse scatter exact "<<ct[0]<<" "<<ct[1]<<endl;
 auto sparse=[&](const unordered_map<size_t,I>& m,size_t k)->I{auto p=m.find(k);return p==m.end()?0:p->second;};
 auto b7=makebank(7);auto B7=[&](int a,int j){return getbank(b7,7,a,j);};HashStream h7;mpz_class rawZ=0,rawNZ=0;
 en(7,[&](int j,int ii,int a,I w){size_t k=(size_t)j*C+ii;I dj=sparse(delta,k);X av=action(getbase,a,j,0,6)+sparse(ad,k);mpz_class aa=tobig(av);I v;auto&r=rec[7];if(!dj){v=to64(av);rawZ+=w*aa*aa;}else{mpz_class raw=N[1]*aa-M[1]*dj,b=roundaway(raw,N[1]),er=N[1]*b-raw;v=convert(b);rawNZ+=w*raw*raw;r.err+=w*er*er;r.g1+=mpz_class(w)*D*dj*b;}setbank(b7,7,j,ii,v);h7.add(v);r.count++;r.max=max(r.max,abs(v));r.weight+=w;r.g2+=mpz_class(w)*v*v;r.h1+=mpz_class(w)*D*v*aa;});
 rec[7].raw=D*D*(N[1]*N[1]*rawZ+rawNZ);rec[7].sha=h7.finish();checkrec(rec[7],7);unordered_map<size_t,I>().swap(delta);cout<<"B7 complete "<<rec[7].sha<<endl;
 auto b6=makebank(6);auto B6=[&](int a,int j){return getbank(b6,6,a,j);};HashStream h6;mpz_class den=N[2]*D,t56=0,t67=0;array<mpz_class,7> new6{};
 en(6,[&](int j,int ii,int a,I w){size_t k=(size_t)j*C+ii;X ab5=action(B5,a,j,5,5),ab7=action(B7,a,j,7,7),aold=X(D)*(action(getbase,a,j,0,6)+sparse(ad,k))-1177*ab5,av=aold-947*ab7,q=X(D)*getbase(a,j);mpz_class qq=tobig(q),aa=tobig(av),ba=tobig(ab7),ao=tobig(aold),raw=N[2]*aa-M[2]*qq,b=roundaway(raw,den),er=den*b-raw;I v=convert(b);setbank(b6,6,j,ii,v);h6.add(v);auto&r=rec[6];r.count++;r.max=max(r.max,abs(v));r.raw+=w*raw*raw;r.err+=w*er*er;r.weight+=w;r.g1+=w*qq*b;r.g2+=w*b*b;r.h1+=w*b*aa;new6[4]+=w*ao*ba;new6[5]+=w*ba*ba;new6[6]+=w*qq*ba;t56+=w*b*tobig(ab5);t67+=w*b*ba;});
 rec[6].sha=h6.finish();checkrec(rec[6],6);assert(new6==ctrl6);unordered_map<size_t,I>().swap(ad);cout<<"B6 complete "<<rec[6].sha<<endl;
 array<array<array<mpz_class,5>,5>,8> ss{};array<array<mpz_class,2>,8>s0c{};array<uint64_t,8>cnts{};
 mpz_class t45=0,t45rev=0,t56rev=0,t67rev=0,ct33=0,ct44=0,ct34=0,ct34rev=0;
 for(int r=2;r<=6;r++)en(r,[&](int j,int ii,int a,I w){array<X,5>v={action(C3,a,j,3,3),action(C4,a,j,4,4),action(B5,a,j,5,5),action(B6,a,j,6,6),action(B7,a,j,7,7)};array<mpz_class,5>b;for(int i=0;i<5;i++)b[i]=tobig(v[i]);
 for(int i=0;i<2;i++)if(v[i])ss[r][i][i]+=w*b[i]*b[i];
 for(int i=0;i<5;i++)for(int k=i+1;k<5;k++)if(k-i<=2&&v[i]&&v[k])ss[r][i][k]+=w*b[i]*b[k];
 if(r<=5){X aq=X(D)*action(getbase,a,j,0,6)-1177*v[2]-1197*v[3];for(int i=0;i<2;i++)if(v[i])s0c[r][i]+=w*tobig(aq)*b[i];}
 if(r==3){mpz_class x=tobig(C3(a,j));ct33+=w*x*b[0];ct34+=w*x*b[1];}
 if(r==4){mpz_class x=tobig(C4(a,j));ct44+=w*x*b[1];ct34rev+=w*x*b[0];t45+=w*x*b[2];}
 if(r==5){mpz_class x=tobig(B5(a,j));t45rev+=w*x*b[1];t56rev+=w*x*b[3];}
 cnts[r]++;});
 assert(ct33==oldT[1][1]&&ct44==oldT[2][2]&&ct34==oldT[1][2]&&ct34==ct34rev&&t45==t45rev&&t56==t56rev);
 vector<I>().swap(base);vector<I>().swap(b5);vector<I>().swap(c3);vector<I>().swap(c4);cout<<"low rank full crosses done"<<endl;
 en(7,[&](int j,int ii,int a,I w){X x=action(B6,a,j,6,6),y=action(B7,a,j,7,7);mpz_class u=tobig(x),v=tobig(y);ss[7][3][4]+=w*u*v;t67rev+=w*tobig(B7(a,j))*u;cnts[7]++;});assert(t67==t67rev);
 for(int r=2;r<=7;r++)assert(cnts[r]==rows[r]);cout<<"complete rank7 overlaps and T reverse done"<<endl;
 ofstream o("cross-moments.json");o<<"{\"qprimeSHA\":\""<<qsha<<"\"";
 for(int r:{5,6,7,3,4}){auto&z=rec[r];o<<",\""<<(r<5?"C":"B")<<r<<"\":{\"raw\":\""<<z.raw<<"\",\"error\":\""<<z.err<<"\",\"weight\":\""<<z.weight<<"\",\"g1\":\""<<z.g1<<"\",\"g2\":\""<<z.g2<<"\",\"h1\":\""<<z.h1<<"\",\"max\":"<<z.max<<",\"count\":"<<z.count<<",\"sha\":\""<<z.sha<<"\"}";}
 o<<",\"T45\":\""<<t45<<"\",\"T56\":\""<<t56<<"\",\"T67\":\""<<t67<<"\",\"reverse\":[\""<<t45rev<<"\",\""<<t56rev<<"\",\""<<t67rev<<"\"],\"ranks\":[";
 for(int r=2;r<=7;r++){if(r>2)o<<",";o<<"{\"rank\":"<<r<<",\"rows\":\""<<cnts[r]<<"\",\"expanded\":\""<<expanded[r]<<"\",\"S0C\":[\""<<s0c[r][0]<<"\",\""<<s0c[r][1]<<"\"],\"S\":[";
 for(int i=0;i<5;i++){if(i)o<<",";o<<"[";for(int j=0;j<5;j++){if(j)o<<",";o<<"\""<<ss[r][i][j]<<"\"";}o<<"]";}o<<"]}";}
 o<<"]}\n";o.close();cout<<"frozen exact cross receipts"<<endl;
}
