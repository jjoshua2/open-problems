#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using K=uint64_t;using U=uint32_t;using I=int64_t;using Z=mpz_class;using F=mpq_class;
constexpr K BMask=(1ULL<<49)-1;constexpr U MISS=UINT32_MAX;constexpr I S12=1000000000000LL,S14=100000000000000LL;
K p[7];I L,W[7],T[6],edgePh[7][72],costP[7][2][71];
struct Params{I budget,phi,shift;Z den,base;array<Z,6> hop;array<array<Z,71>,7> cost,up,dn;};
array<Params,128> pars;
array<int,7> decode(K k){array<int,7>a{};K t=k&BMask;for(int j=0;j<7;j++){a[j]=t%73;t/=73;}assert(!t);return a;}
K packed(K k){K v=(k>>49)<<49;auto a=decode(k);for(int j=0;j<7;j++)v|=(K)a[j]<<(7*j);return v;}
template<class Fn>void ngh(K k,Fn f){int e=k>>49;K t=k&BMask;auto a=decode(k);
 for(int j=0;j<6;j++){int v=(e>>j)&3;if(v==1||v==2)f((K(e^(3<<j))<<49)|t,T[j],0,j,0);}
 for(int j=0;j<7;j++)if(e>>j&1){int r=a[j];assert(r<=70);if(r)f(k-p[j],edgePh[j][r],1,j,r);if(r<70)f(k+p[j],edgePh[j][r+1],2,j,r);}
}
I ceilScaled(F x,I scale){assert(x>=0);Z z=x.get_num()*scale,den=x.get_den(),v;mpz_cdiv_q(v.get_mpz_t(),z.get_mpz_t(),den.get_mpz_t());assert(v.fits_slong_p()&&v>=0);return v.get_si();}
void sector(ifstream& in,int n,size_t Pn,size_t Qn,size_t EPP,size_t EPQ,int ne){
 vector<int> es;for(int k=0;k<ne;k++){int e;in>>e;Params& a=pars[e];in>>a.budget>>a.phi>>a.shift>>a.den>>a.base;for(auto&v:a.hop)in>>v;for(auto ar:{&a.cost,&a.up,&a.dn})for(auto& r:*ar)for(auto&v:r)in>>v;es.push_back(e);}
 vector<K> pk,qk;pk.reserve(Pn);qk.reserve(Qn);unordered_map<K,U> pm,qm;pm.reserve(Pn*1.2);qm.reserve(Qn*1.2);
 // Independent base73 physical coordinates, fixed immutable witness row order: electron then lex occupations.
 for(int e:es){I suff[8]{};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);
 auto rec=[&](auto&& self,int j,I b,K k)->void{if(j==7){K keyv=(K(e)<<49)|k;assert(pm.emplace(keyv,pk.size()).second);pk.push_back(keyv);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=b)self(self,j+1,b-v,k+p[j]*r);}};rec(rec,0,pars[e].budget,0);
 }assert(pk.size()==Pn);
 vector<I> witness;bool has=n<3;ifstream wf("/tmp/ap16_weighted_seven_pair/witness-n"+to_string(n)+".txt");
 if(has){I q;while(wf>>q){assert(q>0);witness.push_back(q);}assert(witness.size()==Pn);}else assert(!wf);
 vector<Z> qs12,qs14;if(has)qs12.reserve(Qn);
 size_t pp=0,pq=0;
 for(size_t i=0;i<pk.size();i++)ngh(pk[i],[&](K k,I f,int kind,int j,int r){if(pm.find(k)!=pm.end())pp++;else{pq++;auto [it,newq]=qm.emplace(k,qk.size());if(newq){qk.push_back(k);if(has)qs12.emplace_back(0);}if(has)qs12[it->second]+=Z(f)*witness[i];}});
 assert(qk.size()==Qn&&pp==EPP&&pq==EPQ);cout<<"census "<<n<<" "<<Pn<<" "<<Qn<<" "<<pp<<" "<<pq<<endl;
 vector<Z> dq(Qn);
 for(size_t i=0;i<Qn;i++){K k=qk[i];int e=k>>49;auto occ=decode(k);auto& a=pars[e];Z v=a.base;for(int j=0;j<7;j++)v+=a.cost[j][occ[j]];
 assert(1000*v>Z(n<3?634:184)*a.den);
 // Missing Q->P contributions from independent Q-side traversal.
 ngh(k,[&](K kk,I, int kind,int j,int r){if(pm.find(kk)!=pm.end())v+=(kind==0?a.hop[j]:kind==1?a.dn[j][r]:a.up[j][r]);});assert(v>0);dq[i]=move(v);
 }
 vector<pair<K,U>> order;order.reserve(Qn);for(U i=0;i<Qn;i++)order.emplace_back(packed(qk[i]),i);sort(order.begin(),order.end());
 vector<U> mate(Qn,MISS);vector<int> bond(Qn,-1);
 vector<I> weights(T,T+6);sort(weights.begin(),weights.end(),greater<I>());weights.erase(unique(weights.begin(),weights.end()),weights.end());
 ifstream match("/tmp/ap16_weighted_seven_pair/matching-n"+to_string(n)+".tsv");string header;getline(match,header);
 size_t pairs=0;vector<size_t> mc;
 for(I w:weights){size_t c=0;
 for(auto [ord,i]:order){if(mate[i]!=MISS)continue;K k=qk[i];int e=k>>49;K t=k&BMask;U best=MISS;K bp=ULLONG_MAX;int bj=-1;
  for(int j=0;j<6;j++)if(T[j]==w&&(((e>>j)&3)==1||((e>>j)&3)==2)){K v=(K(e^(3<<j))<<49)|t;auto it=qm.find(v);if(it==qm.end()||mate[it->second]!=MISS)continue;K vp=packed(v);if(vp>ord&&vp<bp){bp=vp;best=it->second;bj=j;}}
  if(best!=MISS){I ww;K low,high;assert(match>>ww>>low>>high);assert(ww==w&&low==ord&&high==bp);mate[i]=best;mate[best]=i;bond[i]=bond[best]=bj;c++;}
 }mc.push_back(c);pairs+=c;}
 assert(!(match>>header));cout<<"matching "<<n<<" "<<pairs;for(auto c:mc)cout<<" "<<c;cout<<endl;
 vector<pair<K,U>>().swap(order);
 if(has)qs14=qs12;
 I max12=0,max14=0;
 for(size_t i=0;i<Qn;i++){int e=qk[i]>>49;auto& a=pars[e];F di(dq[i],a.den);di.canonicalize();assert(di>0);U j=mate[i];
 if(j==MISS){F inv=1/di;I i12=ceilScaled(inv,S12),i14=ceilScaled(inv,S14);max12=max(max12,i12);max14=max(max14,i14);if(has){qs12[i]*=i12;qs14[i]*=i14;}continue;}
 if(j<i)continue;assert(mate[j]==i&&bond[j]==bond[i]);int ep=qk[j]>>49;auto& b=pars[ep];F dj(dq[j],b.den),hop(T[bond[i]],L),ratio(b.phi,a.phi);dj.canonicalize();hop.canonicalize();ratio.canonicalize();assert(dj>0&&hop>0&&ratio>0);
 // Independently compute 2x2 diagonal matrix entries then standard exact determinant.
 F ii=di+hop*ratio,jj=dj+hop/ratio,det=ii*jj-hop*hop;assert(det>0);
 F vi=jj/det,vj=ii/det,vij=hop/det;assert(vi>0&&vj>0&&vij>0);
 I a12=ceilScaled(vi,S12),b12=ceilScaled(vj,S12),o12=ceilScaled(vij,S12),a14=ceilScaled(vi,S14),b14=ceilScaled(vj,S14),o14=ceilScaled(vij,S14);
 max12=max({max12,a12,b12,o12});max14=max({max14,a14,b14,o14});
 if(has){Z x=qs12[i],y=qs12[j];qs12[i]=a12*x+o12*y;qs12[j]=b12*y+o12*x;x=qs14[i];y=qs14[j];qs14[i]=a14*x+o14*y;qs14[j]=b14*y+o14*x;}
 }
 cout<<"inverse "<<n<<" max ceilings "<<max12<<" "<<max14<<endl;
 if(!has){cout<<"no frozen witness n3; fixed solver NONWIN, no target lambda proof"<<endl;return;}
 vector<Z>().swap(dq);
 Z min12,min14;bool first=true;size_t bad12=0,bad14=0;
 // Full independent row re-traversal; no stored edge list, no optimizer.
 for(size_t i=0;i<Pn;i++){K k=pk[i];int e=k>>49;auto o=decode(k);I diag=pars[e].shift;for(int j=0;j<7;j++)diag+=W[j]*o[j];
 Z v=Z(diag)*witness[i],c12=0,c14=0;
 ngh(k,[&](K kk,I f,int kind,int j,int r){auto it=pm.find(kk);if(it!=pm.end())v-=Z(f)*witness[it->second];else{U q=qm.at(kk);c12+=Z(f)*qs12[q];c14+=Z(f)*qs14[q];}});
 Z v12=v*L*S12-c12,v14=v*L*S14-c14;
 if(first||v12<min12)min12=v12;if(first||v14<min14)min14=v14;first=false;bad12+=v12<=0;bad14+=v14<=0;
 }assert(!bad12&&!bad14);
 cout<<"rows "<<n<<" "<<bad12<<" "<<min12<<" "<<Z(L)*L*S12<<" "<<bad14<<" "<<min14<<" "<<Z(L)*L*S14<<endl;
}
int main(){
 for(int i=0;i<7;i++)p[i]=i?73*p[i-1]:1;ifstream f("input.txt");assert(f>>L);for(auto&x:W)f>>x;for(auto&x:T)f>>x;for(auto&ar:edgePh)for(auto&x:ar)f>>x;for(auto&j:costP)for(auto&o:j)for(auto&x:o)f>>x;
 for(int n=1;n<=3;n++){int nn,ne;size_t P,Q,pp,pq;assert(f>>nn>>P>>Q>>pp>>pq>>ne);assert(nn==n);sector(f,n,P,Q,pp,pq,ne);}
}
