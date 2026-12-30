#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using W=__uint128_t;using T=array<int,16>;
constexpr int C=440;
vector<T> ns;vector<int> ranks,occ;vector<I> metric0;unordered_map<U,int> lookup;U powers[16];I fac[8];
U key(T const&t){U u=0;for(int i=0;i<16;i++)u+=powers[i]*t[i];return u;}
void tuples(T&t,int i,int left,int r){if(i==15){t[i]=left;int jpos=count_if(t.begin(),t.end(),[](int x){return x>0;});if(r==7&&jpos>5)return;occ.push_back(jpos);assert(lookup.emplace(key(t),ns.size()).second);ns.push_back(t);ranks.push_back(r);I w=5040;for(int n:t){assert(w%fac[n]==0);w/=fac[n];}metric0.push_back(w);return;}for(int x=0;x<=left;x++){t[i]=x;tuples(t,i+1,left-x,r);}}
mpz_class mp(X x){bool neg=x<0;W a=neg?-W(x):W(x);uint64_t v[2]={uint64_t(a),uint64_t(a>>64)};mpz_class m;mpz_import(m.get_mpz_t(),2,-1,8,0,0,v);return neg?-m:m;}
struct Hop{int a,i,j;};
int main(){auto overall=chrono::steady_clock::now();
 fac[0]=1;for(int i=1;i<=7;i++)fac[i]=i*fac[i-1];for(int i=0;i<16;i++)powers[i]=i?8*powers[i-1]:1;
 T t{};array<int,9>off{};for(int r=0;r<=7;r++){off[r]=ns.size();tuples(t,0,r,r);}off[8]=ns.size();int n=ns.size();assert(off[5]==4845&&off[6]==20349&&off[7]==74613&&n==185669);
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
 ifstream b6("../ap16_partial_displacement_rank6_peer/B6.tsv");U b6rows=0;I b6max=0;
 for(int j=off[6];j<off[7];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  assert(b6>>packed>>val);assert(packed>>48==(U)masks[canon[ii]]&&abs(val)<=1000000000000LL);
  T tu{};for(int k=0;k<16;k++)tu[k]=(packed>>(3*k))&7;assert(tu==ns[j]);q[(size_t)j*C+ii]=val;b6rows++;b6max=max(b6max,abs(val));}
 assert(!(b6>>extra)&&b6rows==21830340&&b6max==13356025744LL);
 I J,jw[8][8][8][8];ifstream pin("overlap-int.txt");assert(pin>>J);for(auto&x:jw)for(auto&y:x)for(auto&z:y)for(auto&v:z)assert(pin>>v);assert(!(pin>>extra));I mx=0;for(auto&x:jw)for(auto&y:x)for(auto&z:y)for(auto v:z)mx=max(mx,abs(v));
 X bound=X(4)*16*36*mx*10000000000000LL;assert(bound>0&&bound<(X(1)<<125));
 I zn;ifstream zf("zhat.txt");assert(zf>>zn&&zn>0&&zn<(1LL<<48));
 mpz_class znum=zn,den=mpz_class(1)<<48;den*=J;mpz_class halfden=den/2;
 constexpr I DD=16777216,K5=-33250099,K6=-27696809;mpz_class bigD=DD,bigK=K5,bigK6=K6,dB=den*64*bigD;
 auto roundB=[&](X a0,X a1,X b0,X b1,X c0,X c1){mpz_class a=bigD*(mp(a0)*halfden+mp(a1)*znum)+bigK*(mp(b0)*halfden+mp(b1)*znum)+bigK6*(mp(c0)*halfden+mp(c1)*znum);bool neg=a<0;if(neg)a=-a;mpz_class q,r;mpz_fdiv_qr(q.get_mpz_t(),r.get_mpz_t(),a.get_mpz_t(),dB.get_mpz_t());if(2*r>=dB)q++;assert(q.fits_slong_p()&&q<=10000000000000L);return I(neg?-q.get_si():q.get_si());};
 struct Counts{U hop=0,phon=0,phop=0,pphon=0,self=0,dups=0,zero=0,rows=0,expanded=0;};
 auto actions=[&](int j,int ii,int o,int low,int high,Counts&c){
  int a=canon[ii],m=masks[a],r=ranks[j];size_t s=(size_t)j*C+ii;X v0=0,v1=0;
  array<size_t,640>targets{};size_t nt=0;
  auto count=[&](size_t k,bool ish,bool zero){assert(nt<targets.size());targets[nt++]=k;if(k==s)c.self++;if(zero)c.zero++;if(ish){c.hop++;c.phop+=o;}else{c.phon++;c.pphon+=o;}};
  if(low<=r&&r<=high)v0=X(2)*(4*r-63)*get(s);
  for(int h=0;h<16;h++){int sg=(m>>h&1)?-3:3;
   if(ns[j][h]&&low<=r-1&&r-1<=high){int d=lookup.at(tk[j]-powers[h]);size_t k=slot(a,d);v0+=X(sg)*ns[j][h]*get(k);count(k,false,false);}
   if(r<7&&low<=r+1&&r+1<=high&&(r!=6||occ[j]+(ns[j][h]==0)<=5)){int d=lookup.at(tk[j]+powers[h]);size_t k=slot(a,d);v0+=X(sg)*get(k);count(k,false,false);}}
  for(auto h:hops[a]){int ri=ns[j][h.i],rj=ns[j][h.j],spect=r-ri-rj;U base=tk[j]-powers[h.i]*ri-powers[h.j]*rj;assert(spect>=0);
   for(int x=0;x<=high-spect;x++)for(int y=max(0,low-spect-x);y<=high-spect-x;y++){if(spect+x+y==7&&occ[j]-(ri>0)-(rj>0)+(x>0)+(y>0)>5)continue;int d=lookup.at(base+powers[h.i]*x+powers[h.j]*y);size_t k=slot(h.a,d);I v=jw[ri][rj][x][y];v1-=X(4)*v*get(k);count(k,true,v==0);}}
  sort(targets.begin(),targets.begin()+nt);for(size_t j=1;j<nt;j++)if(targets[j]==targets[j-1])c.dups++;
  assert(v1>=-bound&&v1<=bound&&v0>-(X(1)<<63)&&v0<(X(1)<<63));c.rows++;c.expanded+=o;
  return pair<X,X>(v0,v1);
 };
 // Exact pre-action literal link census; every raw output counted including duplicates.
 array<U,8> rc{},ec{};U predicted=0;array<U,7> pc{},ph{},pph{};
 auto choose2=[](int n)->U{return n<2?0:U(n)*(n-1)/2;};
 auto pre=[&](int j,int ii,int o,int low,int high,int branch){
  int r=ranks[j],a=canon[ii];U hop=0,phon=0;
  for(int h=0;h<16;h++){if(ns[j][h]&&low<=r-1&&r-1<=high)phon++;if(r<7&&low<=r+1&&r+1<=high&&(r!=6||occ[j]+(ns[j][h]==0)<=5))phon++;}
  for(auto h:hops[a]){int ri=ns[j][h.i],rj=ns[j][h.j],spect=r-ri-rj,jpos=occ[j]-(ri>0)-(rj>0);if(high==7){assert(low==7);int u=7-spect;hop+=u==0?(jpos<=5):2*(jpos<=4)+(u-1)*(jpos<=3);}else{hop+=choose2(high-spect+2)-choose2(low-spect+1);}}
  predicted+=hop+phon;pc[branch]+=hop+phon;ph[branch]+=hop*o;pph[branch]+=phon*o;
 };
 for(int j=0;j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;int r=ranks[j];rc[r]++;ec[r]+=o;
  if(r==7){pre(j,ii,o,0,4,0);pre(j,ii,o,5,5,1);pre(j,ii,o,6,6,2);pre(j,ii,o,7,7,6);}
  else pre(j,ii,o,7,7,r<5?3:r==5?4:5);}
 assert(rc[6]==21830340&&accumulate(rc.begin(),rc.begin()+7,0ULL)==30018404&&ec[7]==12870ULL*111056);
 assert(predicted<=2350000000ULL);
 assert(ph[0]+ph[1]+ph[2]==17589411840ULL&&ph[3]+ph[4]+ph[5]==17589411840ULL&&ph[6]==21549445632ULL);
 assert(pph[0]+pph[1]+pph[2]==6433146720ULL&&pph[3]+pph[4]+pph[5]==6433146720ULL&&pph[6]==0);
 cout<<"pre-action exact census total raw "<<predicted<<" rank7 "<<rc[7]<<" physical "<<ec[7]<<endl;
 ofstream preo("preflight.json");preo<<"{\"predictedLinks\":"<<predicted<<",\"rank7Rows\":"<<rc[7]<<",\"rank7Physical\":"<<ec[7]<<",\"branchLinks\":[";for(int i=0;i<7;i++){if(i)preo<<",";preo<<pc[i];}preo<<"]}\n";preo.close();
 mpz_class N1=0;array<mpz_class,3> C0{},C1{},R0{},R1{};mpz_class T70=0,T71=0;
 array<Counts,7> cnt{};I bmax=0;U bzeros=0;
 auto start=chrono::steady_clock::now();auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 ofstream bf("B7.tsv");size_t count7=0;
 for(int j=off[7];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;size_t s=(size_t)j*C+ii;assert(q[s]==LLONG_MIN);
  array<pair<X,X>,3> av{actions(j,ii,o,0,4,cnt[0]),actions(j,ii,o,5,5,cnt[1]),actions(j,ii,o,6,6,cnt[2])};
  I u=roundB(av[0].first,av[0].second,av[1].first,av[1].second,av[2].first,av[2].second);q[s]=u;bmax=max(bmax,abs(u));bzeros+=(u==0);
  U packed=U(masks[canon[ii]])<<48;for(int h=0;h<16;h++)packed|=U(ns[j][h])<<(3*h);bf<<packed<<'\t'<<u<<'\n';
  mpz_class w=o*metric0[j];N1+=w*u*u;for(int i=0;i<3;i++){C0[i]+=w*u*mp(av[i].first);C1[i]+=w*u*mp(av[i].second);}
  if(++count7==65536){double sec=elapsed(),est=2*sec*rc[7]/65536*3+120,used=chrono::duration<double>(chrono::steady_clock::now()-overall).count();cout<<"preflight fixed B sample "<<sec<<" conservative forecast "<<est<<" elapsed "<<used<<endl;assert(est+used<850);ofstream fo("forecast.json");fo<<"{\"sampleSeconds\":"<<sec<<",\"forecastSeconds\":"<<est<<",\"elapsed\":"<<used<<"}\n";}
 }
 bf.close();assert(bf&&count7==rc[7]&&N1>0&&bmax<=10000000000000LL);
 cout<<"B7 done "<<count7<<" zero "<<bzeros<<" max "<<bmax<<" seconds "<<elapsed()<<endl;
 for(int j=0;j<off[7];j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);int i=ranks[j]<5?0:ranks[j]==5?1:2;
  auto [v0,v1]=actions(j,ii,o,7,7,cnt[i+3]);mpz_class w=o*metric0[j];R0[i]+=w*u*mp(v0);R1[i]+=w*u*mp(v1);}
 assert(C0==R0&&C1==R1);
 cout<<"reverse split cross exact match seconds "<<elapsed()<<endl;
 for(int j=off[7];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);auto[v0,v1]=actions(j,ii,o,7,7,cnt[6]);mpz_class w=o*metric0[j];T70+=w*u*mp(v0);T71+=w*u*mp(v1);}
 assert(cnt[6].rows==rc[7]&&cnt[6].expanded==ec[7]);U total=0;
 for(int i=0;i<7;i++){auto c=cnt[i];assert(c.hop+c.phon==pc[i]&&c.phop==ph[i]&&c.pphon==pph[i]);total+=c.hop+c.phon;}
 assert(total==predicted);
 mpz_class C0sum=bigD*C0[0]+bigK*C0[1]+bigK6*C0[2],C1sum=bigD*C1[0]+bigK*C1[1]+bigK6*C1[2];assert(C0sum==bigD*R0[0]+bigK*R0[1]+bigK6*R0[2]&&C1sum==bigD*R1[0]+bigK*R1[1]+bigK6*R1[2]);
 ofstream of("moments.json");of<<"{\"J\":"<<J<<",\"N1\":\""<<N1<<"\"";array<string,3> names{"q4","B5","B6"};for(int i=0;i<3;i++)of<<",\""<<names[i]<<"cross0\":\""<<C0[i]<<"\",\""<<names[i]<<"cross1\":\""<<C1[i]<<"\",\""<<names[i]<<"reverse0\":\""<<R0[i]<<"\",\""<<names[i]<<"reverse1\":\""<<R1[i]<<"\"";of<<",\"cross0\":\""<<C0sum<<"\",\"cross1\":\""<<C1sum<<"\",\"self0\":\""<<T70<<"\",\"self1\":\""<<T71<<"\",\"Bmax\":"<<bmax<<",\"Bzeros\":"<<bzeros<<"}\n";
 ofstream cf("census.json");cf<<"{\"totalLinks\":"<<total;
 auto cwrite=[&](string n,Counts c){cf<<",\""<<n<<"\":{\"rows\":"<<c.rows<<",\"expanded\":"<<c.expanded<<",\"hop\":"<<c.hop<<",\"phonon\":"<<c.phon<<",\"physicalHop\":"<<c.phop<<",\"physicalPhonon\":"<<c.pphon<<",\"selfLinks\":"<<c.self<<",\"duplicate\":"<<c.dups<<",\"zero\":"<<c.zero<<"}";};
 for(int i=0;i<3;i++){cwrite("B7_to_"+names[i],cnt[i]);cwrite(names[i]+"_to_B7",cnt[i+3]);}cwrite("B7_to_B7",cnt[6]);cf<<"}\n";
 cout<<"complete independent B7 split cross/self moments and total raw "<<total<<" seconds "<<elapsed()<<endl;
}
