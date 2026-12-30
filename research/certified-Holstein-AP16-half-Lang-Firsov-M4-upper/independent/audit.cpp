#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using U=uint64_t;using X=__int128;using W=__uint128_t;using T=array<int,16>;
constexpr int C=440;
vector<T> ns;vector<int> ranks;vector<I> metric0;unordered_map<U,int> lookup;U powers[16];I fac[6];
U key(T const&t){U u=0;for(int i=0;i<16;i++)u+=powers[i]*t[i];return u;}
void tuples(T&t,int i,int left,int r){if(i==15){t[i]=left;assert(lookup.emplace(key(t),ns.size()).second);ns.push_back(t);ranks.push_back(r);I w=24;for(int n:t){assert(w%fac[n]==0);w/=fac[n];}metric0.push_back(w);return;}for(int x=0;x<=left;x++){t[i]=x;tuples(t,i+1,left-x,r);}}
mpz_class mp(X x){bool neg=x<0;W a=neg?-W(x):W(x);uint64_t v[2]={uint64_t(a),uint64_t(a>>64)};mpz_class m;mpz_import(m.get_mpz_t(),2,-1,8,0,0,v);return neg?-m:m;}
struct Hop{int a,i,j;};
int main(){
 fac[0]=1;for(int i=1;i<=5;i++)fac[i]=i*fac[i-1];for(int i=0;i<16;i++)powers[i]=i?5*powers[i-1]:1;
 T t{};array<int,6>off{};for(int r=0;r<=4;r++){off[r]=ns.size();tuples(t,0,r,r);}off[5]=ns.size();int n=ns.size();assert(n==4845);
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
 for(int j=0;j<n;j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  assert(f>>packed>>val);assert(packed>>48==(U)masks[canon[ii]]&&abs(val)<=1000000000000LL);
  T tu{};for(int k=0;k<16;k++)tu[k]=(packed>>(3*k))&7;assert(tu==ns[j]);
  q[(size_t)j*C+ii]=val;nread++;maxq=max(maxq,abs(val));}
 string extra;assert(!(f>>extra)&&nread==1950974&&maxq==1000000000000LL);
 auto get=[&](size_t k){assert(k<q.size()&&q[k]!=LLONG_MIN);return q[k];};
 I L,pl[2][5][5];ifstream pin("overlap-int.txt");assert(pin>>L);for(auto&x:pl)for(auto&y:x)for(auto&z:y)assert(pin>>z);assert(!(pin>>extra));I mx=0;for(auto&x:pl)for(auto&y:x)for(auto z:y)mx=max(mx,abs(z));
 X bound=X(4)*240*mx*mx*1000000000000LL;assert(bound>0&&bound<(X(1)<<125));
 array<mpz_class,5>N{},M0{},M1{};array<uint64_t,5>rows{},expanded{};uint64_t hoplinks=0,phonlinks=0,phop=0,phon=0,self=0,dups=0,zero=0;
 for(int j=0;j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;int a=canon[ii],m=masks[a],r=ranks[j];size_t s=(size_t)j*C+ii;I u=get(s);X v0=X(2)*(4*r-63)*u,v1=0;
 array<size_t,272> target{};size_t nt=0;auto count=[&](size_t k,bool ishop,bool iszero){assert(nt<target.size());target[nt++]=k;if(k==s)self++;if(iszero)zero++;if(ishop){hoplinks++;phop+=o;}else{phonlinks++;phon+=o;}};
 for(int h=0;h<16;h++){int sg=(m>>h&1)?-3:3;if(ns[j][h]){int d=lookup.at(tk[j]-powers[h]);size_t k=slot(a,d);v0+=X(sg)*ns[j][h]*get(k);count(k,false,false);}if(r<4){int d=lookup.at(tk[j]+powers[h]);size_t k=slot(a,d);v0+=X(sg)*get(k);count(k,false,false);}}
 for(auto h:hops[a]){int ri=ns[j][h.i],rj=ns[j][h.j],spect=r-ri-rj;U base=tk[j]-powers[h.i]*ri-powers[h.j]*rj;assert(spect>=0);
  for(int x=0;x<=4-spect;x++)for(int y=0;y<=4-spect-x;y++){int d=lookup.at(base+powers[h.i]*x+powers[h.j]*y);size_t k=slot(h.a,d);I v=pl[0][ri][x],w=pl[1][rj][y];v1-=X(4)*v*w*get(k);count(k,true,v==0||w==0);}}
 sort(target.begin(),target.begin()+nt);for(size_t z=1;z<nt;z++)if(target[z]==target[z-1])dups++;
 assert(v1>=-bound&&v1<=bound&&v0>-(X(1)<<62)&&v0<(X(1)<<62));
 I wgt=o*metric0[j];mpz_class w=wgt;N[r]+=w*u*u;M0[r]+=w*u*mp(v0);M1[r]+=w*u*mp(v1);rows[r]++;expanded[r]+=o;
 }
 assert(phop==1408492800ULL&&phon==399072960ULL);
 assert(accumulate(rows.begin(),rows.end(),0ULL)==1950974&&accumulate(expanded.begin(),expanded.end(),0ULL)==62355150);
 ofstream out("moments.json");out<<"{\"L\":"<<L<<",\"hopLinks\":"<<hoplinks<<",\"phononLinks\":"<<phonlinks<<",\"physicalHopLinks\":"<<phop<<",\"physicalPhononLinks\":"<<phon<<",\"ranks\":[";
 mpz_class n0=0,m0=0,m1=0;for(int r=0;r<=4;r++){if(r)out<<",";out<<"{\"r\":"<<r<<",\"rows\":"<<rows[r]<<",\"expanded\":"<<expanded[r]<<",\"N\":\""<<N[r]<<"\",\"M0\":\""<<M0[r]<<"\",\"M1\":\""<<M1[r]<<"\"}";n0+=N[r];m0+=M0[r];m1+=M1[r];}
 assert(n0>0);out<<"],\"N\":\""<<n0<<"\",\"M0\":\""<<m0<<"\",\"M1\":\""<<m1<<"\"}\n";
 ofstream c("census.json");c<<"{\"rows\":"<<nread<<",\"expanded\":62355150,\"links\":"<<hoplinks+phonlinks<<",\"hopLinks\":"<<hoplinks<<",\"phononLinks\":"<<phonlinks<<",\"selfLinks\":"<<self<<",\"duplicateLinks\":"<<dups<<",\"zeroLinks\":"<<zero<<",\"physicalHops\":"<<nh<<",\"physicalHopLinks\":"<<phop<<",\"physicalPhononLinks\":"<<phon<<"}\n";
 cout<<"Independent exact direct CAR/metric/overlaps all rows "<<nread<<" links "<<hoplinks+phonlinks<<" self "<<self<<" duplicates "<<dups<<" zero "<<zero<<" N/M0/M1 "<<n0<<" "<<m0<<" "<<m1<<endl;
}
