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
 Tuple t{};array<int,8>off{};for(int r=0;r<=6;r++){off[r]=ns.size();tuples(t,0,r,r);}off[7]=ns.size();
 int n6=off[7],n5=off[6];assert(n6==74613&&n5==20349&&off[5]==4845&&off[4]==969&&off[3]==153);
 vector<int> masks,canon;array<int,65536> mi{};mi.fill(-1);for(int m=0;m<65536;m++)if(__builtin_popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
 // Independent base9 ordinal, D16 literal action. Opposite order from author group enumeration.
 vector<Tuple> perms;for(int s:{-1,1})for(int r=0;r<16;r++){Tuple p;for(int i=0;i<16;i++)p[i]=(r+s*i+16)%16;perms.push_back(p);}
 vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];assert(mi[m]>=0);pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==C);
 vector<vector<int>> stabs;vector<int> cind(masks.size(),-1);for(int ii=0;ii<C;ii++){int a=canon[ii];cind[a]=ii;vector<int>s;for(int g=0;g<32;g++)if(pm[a][g]==a)s.push_back(g);stabs.push_back(s);}
 vector<vector<int>> torep(masks.size());vector<int> repindex(masks.size());for(int a=0;a<(int)masks.size();a++){int b=*min_element(pm[a].begin(),pm[a].end());repindex[a]=cind[b];assert(repindex[a]>=0);for(int g=0;g<32;g++)if(pm[a][g]==b)torep[a].push_back(g);}
 vector<U> tk(n6);for(int j=0;j<n6;j++)tk[j]=key(ns[j]);
 vector<array<int,32>> tr(n6);for(int j=0;j<n6;j++)for(int g=0;g<32;g++){U v=0;for(int i=0;i<16;i++)v+=power9[perms[g][i]]*ns[j][i];tr[j][g]=lookup.at(v);}
 auto repSlot=[&](int a,int j){assert(j>=0&&j<n6);int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}assert(best>=0);return pair<int,int>(best,repindex[a]);};
 auto orbit=[&](int j,int ii)->int{int eq=0;for(int g:stabs[ii]){U v=tk[tr[j][g]];if(v<tk[j])return 0;eq+=v==tk[j];}assert(eq>0&&32%eq==0);return 32/eq;};
 array<uint64_t,7> rows{},expanded{};for(int j=0;j<n6;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(o){rows[ranks[j]]++;expanded[ranks[j]]+=o;}}
 uint64_t tot5=0,tot6=0;for(int r=0;r<=6;r++){assert(expanded[r]==12870ULL*(off[r+1]-off[r]));tot6+=rows[r];if(r<=5)tot5+=rows[r];cout<<"rank "<<r<<" reps "<<rows[r]<<" expanded "<<expanded[r]<<endl;}
 assert(tot5==8188064&&tot6==30018404&&rows[3]==328500&&rows[4]==1560534&&rows[5]==6237090&&rows[6]==21830340);
 // Every explicit physical CAR hop, including AP seam; independent remove/insert parity + between parity cross-check.
 vector<vector<int>> hops(masks.size());uint64_t nh=0;for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int seam=abs(i-j)==15;int tmp=m^(1<<i);int par=__builtin_popcount((unsigned)(m&((1<<i)-1)))+__builtin_popcount((unsigned)(tmp&((1<<j)-1)))+seam;int other=seam;for(int k=min(i,j)+1;k<max(i,j);k++)other+=(m>>k)&1;assert(!(par&1)&&((par&1)==(other&1)));hops[a].push_back(mi[tmp|(1<<j)]);nh++;}}}assert(nh==109824);cout<<"explicit signed hops "<<nh<<endl;
 vector<array<int,16>> up(n6),dn(n6);for(int j=0;j<n6;j++)for(int h=0;h<16;h++){dn[j][h]=ns[j][h]?lookup.at(tk[j]-power9[h]):-1;up[j][h]=ranks[j]<6?lookup.at(tk[j]+power9[h]):-1;}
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
 mpz_class N0,M0,N,M,oldRaw,oldErr;ifstream pin("parent-exact.txt");assert(pin>>N0>>M0>>N>>M>>oldRaw>>oldErr);assert(N>0&&N0>0&&M<0&&M0<0);
 auto wgt=[&](int j,int ii)->I{int o=orbit(j,ii);assert(o);return o*metric0[j];};
 vector<I>b5((size_t)(off[6]-off[5])*C,LLONG_MIN);HashStream bh;mpz_class br=0,be=0,bw=0;I bmax=0;uint64_t bc=0;
 for(int j=off[5];j<off[6];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  int a=canon[ii];X aq=action(getbase,a,j,0,6),q=getbase(a,j);mpz_class rr=N0*tobig(aq)-M0*tobig(q),b=roundaway(rr,N0),e=N0*b-rr;I x=to64(frombig(b)),w=wgt(j,ii);b5[(size_t)(j-off[5])*C+ii]=x;bh.add(x);bc++;bmax=max(bmax,abs(x));br+=w*rr*rr;be+=w*e*e;bw+=w;
 }
 string bsha=bh.finish();assert(bc==rows[5]&&bsha=="ccd112413f37578c7b9cbe5d9e04a1f86a88ffc56798d9edac5b93853cb0d7ce"&&br==oldRaw&&be==oldErr&&4*be<=N0*N0*bw);cout<<"B5 independently regenerated "<<bc<<" peak "<<bmax<<" SHA "<<bsha<<endl;
 auto getb5=[&](int a,int j)->X{if(j<off[5]||j>=off[6])return 0;auto[k,ii]=repSlot(a,j);I v=b5[(size_t)(k-off[5])*C+ii];assert(v!=LLONG_MIN);return v;};
 auto Q=[&](int a,int j)->X{if(j<0||j>=n6)return 0;return X(D)*getbase(a,j)+X(K5)*getb5(a,j);};
 vector<X> c3((size_t)(off[4]-off[3])*C,XSENT),c4((size_t)(off[5]-off[4])*C,XSENT);
 mpz_class G[3][3]{},T[3][3]{};G[0][0]=N;T[0][0]=M;array<mpz_class,2> cr{},ce{},cw{};array<X,2> cmax{};array<string,2> csha{};
 for(int r=3;r<=4;r++){
  int b=r-3,z=r-2;auto&c=r==3?c3:c4;HashStream hh;uint64_t count=0;
  for(int j=off[r];j<off[r+1];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
   int a=canon[ii];X aq=X(D)*action(getbase,a,j,0,6);if(r==4)aq+=X(K5)*action(getb5,a,j,5,5);X q=Q(a,j);
   mpz_class aa=tobig(aq),qq=tobig(q),rr=N*aa-M*qq,den=N*D,cv=roundaway(rr,den),err=den*cv-rr;X val=frombig(cv);I w=wgt(j,ii);
   c[(size_t)(j-off[r])*C+ii]=val;hh.add(val);cmax[b]=max(cmax[b],mag(val));count++;cr[b]+=w*rr*rr;ce[b]+=w*err*err;cw[b]+=w;G[0][z]+=w*qq*cv;G[z][z]+=w*cv*cv;T[0][z]+=w*aa*cv;
  }
  csha[b]=hh.finish();assert(count==rows[r]&&4*ce[b]<=N*N*D*D*cw[b]);cout<<"C"<<r<<" independent rows "<<count<<" max "<<fmt(cmax[b])<<" SHA "<<csha[b]<<endl;
 }
 assert(csha[0]=="af7ccf00de7255c4513463e12c84b137f381a3ec6d247caf5f30701cc173c70a"&&csha[1]=="e167b5f90a78947e4a25383e4f97071e09eaf080cfe2b11b67fc0cb83a51b4c0");
 auto getc3=[&](int a,int j)->X{if(j<off[3]||j>=off[4])return 0;auto[k,ii]=repSlot(a,j);X v=c3[(size_t)(k-off[3])*C+ii];assert(v!=XSENT);return v;};
 auto getc4=[&](int a,int j)->X{if(j<off[4]||j>=off[5])return 0;auto[k,ii]=repSlot(a,j);X v=c4[(size_t)(k-off[4])*C+ii];assert(v!=XSENT);return v;};
 G[1][0]=G[0][1];G[2][0]=G[0][2];T[1][0]=T[0][1];T[2][0]=T[0][2];mpz_class alt3=0,alt4=0,reverse=0;array<uint64_t,7> contraction{};
 for(int j=off[2];j<off[6];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  int r=ranks[j],a=canon[ii];I w=wgt(j,ii);X a3=action(getc3,a,j,3,3),a4=action(getc4,a,j,4,4),q=Q(a,j);mpz_class aa3=tobig(a3),aa4=tobig(a4),qq=tobig(q);
  alt3+=w*qq*aa3;alt4+=w*qq*aa4;
  if(r==3){mpz_class c=tobig(getc3(a,j));T[1][1]+=w*c*aa3;T[1][2]+=w*c*aa4;}
  if(r==4){mpz_class c=tobig(getc4(a,j));T[2][2]+=w*c*aa4;reverse+=w*c*aa3;}
  contraction[r]++;
 }
 T[2][1]=reverse;assert(alt3==T[0][1]&&alt4==T[0][2]&&T[1][2]==T[2][1]);for(int r=2;r<=5;r++)assert(contraction[r]==rows[r]);
 ofstream o("peer-pencil.json");o<<"{\"qprimeSHA\":\""<<qsha<<"\",\"B5SHA\":\""<<bsha<<"\",\"B5Raw\":\""<<br<<"\",\"B5RoundingError\":\""<<be<<"\",\"maxbase\": "<<basepeak<<",\"maxB5\":"<<bmax<<",\"directions\":[";
 for(int r=3;r<=4;r++){int i=r-3;if(i)o<<",";o<<"{\"rank\":"<<r<<",\"rows\":"<<rows[r]<<",\"expanded\":"<<expanded[r]<<",\"sha\":\""<<csha[i]<<"\",\"max\":\""<<fmt(cmax[i])<<"\",\"rawResidual\":\""<<cr[i]<<"\",\"roundingError\":\""<<ce[i]<<"\",\"weight\":\""<<cw[i]<<"\"}";}
 o<<"],\"G\":[";for(int i=0;i<3;i++){if(i)o<<",";o<<"[";for(int j=0;j<3;j++){if(j)o<<",";o<<"\""<<G[i][j]<<"\"";}o<<"]";}o<<"],\"T\":[";
 for(int i=0;i<3;i++){if(i)o<<",";o<<"[";for(int j=0;j<3;j++){if(j)o<<",";o<<"\""<<T[i][j]<<"\"";}o<<"]";}
 o<<"],\"alternate\":[\""<<alt3<<"\",\""<<alt4<<"\",\""<<reverse<<"\"],\"contractionRows\":[";for(int r=2;r<=5;r++){if(r>2)o<<",";o<<contraction[r];}o<<"]}\n";o.close();assert(!o.fail());
 cout<<"Independent exact pencil complete; all physical alternate contractions agree"<<endl;
}
