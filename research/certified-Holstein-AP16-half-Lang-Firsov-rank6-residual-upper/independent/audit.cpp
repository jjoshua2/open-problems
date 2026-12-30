#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using W=__uint128_t;using T=array<int,16>;
constexpr int C=440;
vector<T> ns;vector<int> ranks;vector<I> metric0;unordered_map<U,int> lookup;U powers[16];I fac[7];
U key(T const&t){U u=0;for(int i=0;i<16;i++)u+=powers[i]*t[i];return u;}
void tuples(T&t,int i,int left,int r){if(i==15){t[i]=left;assert(lookup.emplace(key(t),ns.size()).second);ns.push_back(t);ranks.push_back(r);I w=720;for(int n:t){assert(w%fac[n]==0);w/=fac[n];}metric0.push_back(w);return;}for(int x=0;x<=left;x++){t[i]=x;tuples(t,i+1,left-x,r);}}
mpz_class mp(X x){bool neg=x<0;W a=neg?-W(x):W(x);uint64_t v[2]={uint64_t(a),uint64_t(a>>64)};mpz_class m;mpz_import(m.get_mpz_t(),2,-1,8,0,0,v);return neg?-m:m;}
struct Hop{int a,i,j;};
int main(){
 fac[0]=1;for(int i=1;i<=6;i++)fac[i]=i*fac[i-1];for(int i=0;i<16;i++)powers[i]=i?7*powers[i-1]:1;
 T t{};array<int,8>off{};for(int r=0;r<=6;r++){off[r]=ns.size();tuples(t,0,r,r);}off[7]=ns.size();int n=ns.size();assert(off[5]==4845&&off[6]==20349&&n==74613);
 vector<int> masks,canon;array<int,65536> mi;mi.fill(-1);for(int m=0;m<65536;m++)if(popcount((unsigned)m)==8){mi[m]=masks.size();masks.push_back(m);}assert(masks.size()==12870);
 vector<T> perms;for(int s:{-1,1})for(int r=0;r<16;r++){T q;for(int i=0;i<16;i++)q[i]=(r+s*i+16)%16;perms.push_back(q);}
 vector<array<int,32>> pm(masks.size());for(int a=0;a<(int)masks.size();a++){for(int g=0;g<32;g++){int m=0;for(int i=0;i<16;i++)m|=((masks[a]>>i)&1)<<perms[g][i];assert(mi[m]>=0);pm[a][g]=mi[m];}if(*min_element(pm[a].begin(),pm[a].end())==a)canon.push_back(a);}assert(canon.size()==C);
 vector<int> cind(masks.size(),-1),repindex(masks.size());vector<vector<int>>stabs,torep(masks.size());
 for(int ii=0;ii<C;ii++){int a=canon[ii];cind[a]=ii;vector<int>s;for(int g=0;g<32;g++)if(pm[a][g]==a)s.push_back(g);stabs.push_back(s);}
 for(int a=0;a<(int)masks.size();a++){int b=*min_element(pm[a].begin(),pm[a].end());repindex[a]=cind[b];assert(repindex[a]>=0);for(int g=0;g<32;g++)if(pm[a][g]==b)torep[a].push_back(g);}
 vector<U>tk(n);for(int j=0;j<n;j++)tk[j]=key(ns[j]);
 vector<array<int,32>>tr(n);for(int j=0;j<n;j++)for(int g=0;g<32;g++){U v=0;for(int i=0;i<16;i++)v+=powers[perms[g][i]]*ns[j][i];tr[j][g]=lookup.at(v);}
 auto slot=[&](int a,int j)->size_t{assert(j>=0&&j<n);int best=-1;for(int g:torep[a]){int d=tr[j][g];if(best<0||tk[d]<tk[best])best=d;}assert(best>=0);return size_t(best)*C+repindex[a];};
 auto orbit=[&](int j,int ii)->int{int eq=0;for(int g:stabs[ii]){U v=tk[tr[j][g]];if(v<tk[j])return 0;eq+=v==tk[j];}assert(eq&&32%eq==0);return 32/eq;};
 vector<vector<Hop>>hops(masks.size());uint64_t nh=0;
 for(int a=0;a<(int)masks.size();a++){int m=masks[a];for(int i=0;i<16;i++)if(m>>i&1)for(int d:{-1,1}){int j=(i+d+16)%16;if(!(m>>j&1)){int seam=abs(i-j)==15,tmp=m^(1<<i);int p=popcount((unsigned)(m&((1<<i)-1)))+popcount((unsigned)(tmp&((1<<j)-1)))+seam,q=seam;for(int k=min(i,j)+1;k<max(i,j);k++)q+=(m>>k)&1;assert(!(p&1)&&((p&1)==(q&1)));int a2=mi[tmp|(1<<j)];assert(a2>=0);hops[a].push_back({a2,i,j});nh++;}}}
 assert(nh==109824);for(int a=0;a<(int)masks.size();a++)for(auto h:hops[a])assert(any_of(hops[h.a].begin(),hops[h.a].end(),[&](Hop b){return b.a==a&&b.i==h.j&&b.j==h.i;}));
 // q key list parsed independently, canonical chart physical rows.
 vector<I> q((size_t)n*C,LLONG_MIN);ifstream f("../ap16_partial_displacement_m4/q.tsv");U packed;I val,maxq=0;uint64_t nread=0;
 for(int j=0;j<off[5];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  assert(f>>packed>>val);assert(packed>>48==(U)masks[canon[ii]]&&abs(val)<=1000000000000LL);
  T tu{};for(int k=0;k<16;k++)tu[k]=(packed>>(3*k))&7;assert(tu==ns[j]);
  q[(size_t)j*C+ii]=val;nread++;maxq=max(maxq,abs(val));}
 string extra;assert(!(f>>extra)&&nread==1950974&&maxq==1000000000000LL);
 auto get=[&](size_t k){assert(k<q.size()&&q[k]!=LLONG_MIN);return q[k];};
 // Independently generated B5, hash pinned and all canonical packed keys checked.
 ifstream b5("../ap16_partial_displacement_rank5_peer/B.tsv");U b5rows=0;I b5max=0;
 for(int j=off[5];j<off[6];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  assert(b5>>packed>>val);assert(packed>>48==(U)masks[canon[ii]]&&abs(val)<=1000000000000LL);
  T tu{};for(int k=0;k<16;k++)tu[k]=(packed>>(3*k))&7;assert(tu==ns[j]);q[(size_t)j*C+ii]=val;b5rows++;b5max=max(b5max,abs(val));}
 assert(!(b5>>extra)&&b5rows==6237090&&b5max==12936291662LL);
 I L,pl[2][7][7];ifstream pin("overlap-int.txt");assert(pin>>L);for(auto&x:pl)for(auto&y:x)for(auto&z:y)assert(pin>>z);assert(!(pin>>extra));I mx=0;for(auto&x:pl)for(auto&y:x)for(auto z:y)mx=max(mx,abs(z));
 X bound=X(4)*16*28*mx*mx*10000000000000LL;assert(bound>0&&bound<(X(1)<<125));
 I zn;ifstream zf("zhat.txt");assert(zf>>zn&&zn>0&&zn<(1LL<<48));
 mpz_class znum=zn,den=mpz_class(1)<<48;den*=mpz_class(L)*L;mpz_class d64=den*64,halfden=den/2;
 constexpr I DD=16777216,K5=-33250099;mpz_class bigD=DD,bigK=K5,dB=den*64*bigD;
 auto roundB=[&](X a0,X a1,X b0,X b1){mpz_class a=bigD*(mp(a0)*halfden+mp(a1)*znum)+bigK*(mp(b0)*halfden+mp(b1)*znum);bool neg=a<0;if(neg)a=-a;mpz_class q,r;mpz_fdiv_qr(q.get_mpz_t(),r.get_mpz_t(),a.get_mpz_t(),dB.get_mpz_t());if(2*r>=dB)q++;assert(q.fits_slong_p()&&q<=10000000000000L);return I(neg?-q.get_si():q.get_si());};
 struct Counts{U hop=0,phon=0,phop=0,pphon=0,self=0,dups=0,zero=0,rows=0,expanded=0;};
 auto actions=[&](int j,int ii,int o,int low,int high,Counts&c){
  int a=canon[ii],m=masks[a],r=ranks[j];size_t s=(size_t)j*C+ii;X v0=0,v1=0;
  array<size_t,500>targets{};size_t nt=0;
  auto count=[&](size_t k,bool ish,bool zero){assert(nt<targets.size());targets[nt++]=k;if(k==s)c.self++;if(zero)c.zero++;if(ish){c.hop++;c.phop+=o;}else{c.phon++;c.pphon+=o;}};
  if(low<=r&&r<=high)v0=X(2)*(4*r-63)*get(s);
  for(int h=0;h<16;h++){int sg=(m>>h&1)?-3:3;
   if(ns[j][h]&&low<=r-1&&r-1<=high){int d=lookup.at(tk[j]-powers[h]);size_t k=slot(a,d);v0+=X(sg)*ns[j][h]*get(k);count(k,false,false);}
   if(r<6&&low<=r+1&&r+1<=high){int d=lookup.at(tk[j]+powers[h]);size_t k=slot(a,d);v0+=X(sg)*get(k);count(k,false,false);}}
  for(auto h:hops[a]){int ri=ns[j][h.i],rj=ns[j][h.j],spect=r-ri-rj;U base=tk[j]-powers[h.i]*ri-powers[h.j]*rj;assert(spect>=0);
   for(int x=0;x<=high-spect;x++)for(int y=max(0,low-spect-x);y<=high-spect-x;y++){int d=lookup.at(base+powers[h.i]*x+powers[h.j]*y);size_t k=slot(h.a,d);I v=pl[0][ri][x],w=pl[1][rj][y];v1-=X(4)*v*w*get(k);count(k,true,v==0||w==0);}}
  sort(targets.begin(),targets.begin()+nt);for(size_t j=1;j<nt;j++)if(targets[j]==targets[j-1])c.dups++;
  assert(v1>=-bound&&v1<=bound&&v0>-(X(1)<<63)&&v0<(X(1)<<63));c.rows++;c.expanded+=o;
  return pair<X,X>(v0,v1);
 };
 // Exact pre-action literal link census; every raw output counted including duplicates.
 array<U,7> rc{},ec{};U predicted=0;array<U,5> pc{},ph{},pph{};
 auto pre=[&](int j,int ii,int o,int low,int high,int branch){
  int r=ranks[j],a=canon[ii];U hop=0,phon=0;
  for(int h=0;h<16;h++){if(ns[j][h]&&low<=r-1&&r-1<=high)phon++;if(r<6&&low<=r+1&&r+1<=high)phon++;}
  for(auto h:hops[a]){int spect=r-ns[j][h.i]-ns[j][h.j];for(int x=0;x<=high-spect;x++)hop+=max(0,high-spect-x-max(0,low-spect-x)+1);}
  predicted+=hop+phon;pc[branch]+=hop+phon;ph[branch]+=hop*o;pph[branch]+=phon*o;
 };
 for(int j=0;j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;int r=ranks[j];rc[r]++;ec[r]+=o;
  if(r==6){pre(j,ii,o,0,4,0);pre(j,ii,o,5,5,1);pre(j,ii,o,6,6,4);}
  else pre(j,ii,o,6,6,r<5?2:3);}
 assert(rc[6]==21830340&&accumulate(rc.begin(),rc.end(),0ULL)==30018404&&ec[6]==12870ULL*54264);
 assert(predicted<=1050000000ULL);
 assert(ph[0]+ph[1]==6441507072ULL&&ph[2]+ph[3]==6441507072ULL&&ph[4]==10429106688ULL);
 assert(pph[0]+pph[1]==3192583680ULL&&pph[2]+pph[3]==3192583680ULL&&pph[4]==0);
 cout<<"pre-action exact census total raw "<<predicted<<" rank6 "<<rc[6]<<" physical "<<ec[6]<<endl;
 ofstream preo("preflight.json");preo<<"{\"predictedLinks\":"<<predicted<<",\"rank6Rows\":"<<rc[6]<<",\"rank6Physical\":"<<ec[6]<<",\"branchLinks\":[";for(int i=0;i<5;i++){if(i)preo<<",";preo<<pc[i];}preo<<"]}\n";preo.close();
 mpz_class N1=0,Ca0=0,Ca1=0,Cb0=0,Cb1=0,Ra0=0,Ra1=0,Rb0=0,Rb1=0,T60=0,T61=0;
 Counts ca,cb,ra,rb,cs;I bmax=0;U bzeros=0;
 auto start=chrono::steady_clock::now();auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 ofstream bf("B6.tsv");size_t count6=0;
 for(int j=off[6];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;size_t s=(size_t)j*C+ii;assert(q[s]==LLONG_MIN);
  auto [a0,a1]=actions(j,ii,o,0,4,ca);auto [b0,b1]=actions(j,ii,o,5,5,cb);I u=roundB(a0,a1,b0,b1);q[s]=u;bmax=max(bmax,abs(u));bzeros+=(u==0);
  U packed=U(masks[canon[ii]])<<48;for(int h=0;h<16;h++)packed|=U(ns[j][h])<<(3*h);bf<<packed<<'\t'<<u<<'\n';
  mpz_class w=o*metric0[j];N1+=w*u*u;Ca0+=w*u*mp(a0);Ca1+=w*u*mp(a1);Cb0+=w*u*mp(b0);Cb1+=w*u*mp(b1);
  if(++count6==65536){double sec=elapsed();double est=2*sec*21830340/65536*4+120;cout<<"preflight fixed B sample "<<sec<<" conservative forecast "<<est<<endl;assert(est<700);ofstream fo("forecast.json");fo<<"{\"sampleSeconds\":"<<sec<<",\"forecastSeconds\":"<<est<<"}\n";}
 }
 bf.close();assert(bf&&count6==21830340&&N1>0&&bmax<=10000000000000LL);
 cout<<"B6 done "<<count6<<" zero "<<bzeros<<" max "<<bmax<<" seconds "<<elapsed()<<endl;
 for(int j=0;j<off[6];j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);
  auto& c=j<off[5]?ra:rb;auto [v0,v1]=actions(j,ii,o,6,6,c);mpz_class w=o*metric0[j];
  if(j<off[5]){Ra0+=w*u*mp(v0);Ra1+=w*u*mp(v1);}else{Rb0+=w*u*mp(v0);Rb1+=w*u*mp(v1);}}
 assert(Ra0==Ca0&&Ra1==Ca1&&Rb0==Cb0&&Rb1==Cb1);
 cout<<"reverse split cross exact match seconds "<<elapsed()<<endl;
 for(int j=off[6];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);auto[v0,v1]=actions(j,ii,o,6,6,cs);mpz_class w=o*metric0[j];T60+=w*u*mp(v0);T61+=w*u*mp(v1);}
 assert(cs.rows==21830340&&cs.expanded==ec[6]);
 array<Counts,5> all{ca,cb,ra,rb,cs};U total=0;
 for(int i=0;i<5;i++){auto c=all[i];assert(c.hop+c.phon==pc[i]&&c.phop==ph[i]&&c.pphon==pph[i]);total+=c.hop+c.phon;}
 assert(total==predicted);
 mpz_class C0=bigD*Ca0+bigK*Cb0,C1=bigD*Ca1+bigK*Cb1;assert(C0==bigD*Ra0+bigK*Rb0&&C1==bigD*Ra1+bigK*Rb1);
 ofstream of("moments.json");of<<"{\"L\":"<<L<<",\"N1\":\""<<N1<<"\",\"q4cross0\":\""<<Ca0<<"\",\"q4cross1\":\""<<Ca1<<"\",\"B5cross0\":\""<<Cb0<<"\",\"B5cross1\":\""<<Cb1<<"\",\"q4reverse0\":\""<<Ra0<<"\",\"q4reverse1\":\""<<Ra1<<"\",\"B5reverse0\":\""<<Rb0<<"\",\"B5reverse1\":\""<<Rb1<<"\",\"cross0\":\""<<C0<<"\",\"cross1\":\""<<C1<<"\",\"self0\":\""<<T60<<"\",\"self1\":\""<<T61<<"\",\"Bmax\":"<<bmax<<",\"Bzeros\":"<<bzeros<<"}\n";
 ofstream cf("census.json");cf<<"{\"totalLinks\":"<<total;
 auto cwrite=[&](string n,Counts c){cf<<",\""<<n<<"\":{\"rows\":"<<c.rows<<",\"expanded\":"<<c.expanded<<",\"hop\":"<<c.hop<<",\"phonon\":"<<c.phon<<",\"physicalHop\":"<<c.phop<<",\"physicalPhonon\":"<<c.pphon<<",\"selfLinks\":"<<c.self<<",\"duplicate\":"<<c.dups<<",\"zero\":"<<c.zero<<"}";};
 cwrite("B6_to_q4",ca);cwrite("B6_to_B5",cb);cwrite("q4_to_B6",ra);cwrite("B5_to_B6",rb);cwrite("B6_to_B6",cs);cf<<"}\n";
 cout<<"complete independent B6 split cross/self moments and total raw "<<total<<" seconds "<<elapsed()<<endl;
}
