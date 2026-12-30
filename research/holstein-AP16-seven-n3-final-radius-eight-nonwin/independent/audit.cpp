#include <bits/stdc++.h>
#include <gmpxx.h>
#include <openssl/sha.h>
using namespace std;using K=uint64_t;using I=int64_t;using U=uint32_t;using X=__int128;using W=__uint128_t;using Z=mpz_class;using F=mpq_class;
constexpr K PMASK=(1ULL<<49)-1;constexpr I BASE=1000000000;K p[7];I L,Wi[7],Ti[6],Fi[7][72],costP[7][2][71];
constexpr int wn[]={12,29,38,42,38,29,12},tn[]={10,33,57,57,33,10};
struct Param{I budget,phi,shift;Z den,base;array<Z,6> hop;array<array<Z,71>,7> cost,up,dn;};
array<Param,128> par;
array<int,7> decode(K k){array<int,7>a{};K t=k&PMASK;for(int j=0;j<7;j++){a[j]=t%79;t/=79;}assert(!t);return a;}
K pack(K k){K v=(k>>49)<<49;auto a=decode(k);for(int j=0;j<7;j++)v|=(K)a[j]<<(7*j);return v;}
K unpack(K k){K v=(k>>49)<<49;for(int j=0;j<7;j++)v+=p[j]*((k>>(7*j))&127);return v;}
template<class Fn>void ngh(K k,Fn f){int e=k>>49;K t=k&PMASK;auto a=decode(k);
 for(int j=0;j<6;j++){int v=(e>>j)&3;if(v==1||v==2)f((K(e^(3<<j))<<49)|t,0,j,0);}
 for(int j=0;j<7;j++)if(e>>j&1){int r=a[j];assert(r<=73);if(r)f(k-p[j],1,j,r);assert(r<78);f(k+p[j],2,j,r);}
}
struct Sha{SHA256_CTX c;string buf;Sha(){SHA256_Init(&c);buf.reserve(1<<20);}void add(string s){buf+=s;if(buf.size()>=1<<20){SHA256_Update(&c,buf.data(),buf.size());buf.clear();}}string finish(){SHA256_Update(&c,buf.data(),buf.size());unsigned char h[32];SHA256_Final(h,&c);string s;const char*d="0123456789abcdef";for(auto v:h){s+=d[v>>4];s+=d[v&15];}return s;}};
string fmt(X v){if(v<0)return "-"+fmt(-v);if(!v)return "0";string s;while(v){s+='0'+v%10;v/=10;}reverse(s.begin(),s.end());return s;}
Z big(X v){return Z(fmt(v));}
X cv(Z z){assert(mpz_sizeinbase(z.get_mpz_t(),2)<125);string s=z.get_str();X v=0;bool neg=s[0]=='-';for(char c:s)if(c!='-')v=v*10+(c-'0');return neg?-v:v;}
X mul(X a,X b){X z;assert(!__builtin_mul_overflow(a,b,&z));return z;}
X add(X a,X b){X z;assert(!__builtin_add_overflow(a,b,&z));return z;}
struct CF{Z den10,den12;X sh10,sh12;array<X,7>w10,w12;array<X,6> hop10,hop12;array<array<X,74>,7> up10,dn10,up12,dn12,uplo,dnlo;};
array<CF,128> cf;
pair<F,F> rt(int r,int digits){Z D;mpz_ui_pow_ui(D.get_mpz_t(),10,digits);Z n=Z(r)*D*D,z;mpz_sqrt(z.get_mpz_t(),n.get_mpz_t());assert(z*z<=n&&(z+1)*(z+1)>n);F lo(z,D),hi(z+1,D);lo.canonicalize();hi.canonicalize();return {lo,hi};}
pair<F,F> magn(int j,int r,bool up,int digits){F a(3*wn[j],400);int v=up?r+1:r;if(up&&v<=2)return {a*F(3,2),a*F(3,2)};if(!up&&v<=2)return {a*F(2*v,3),a*F(2*v,3)};auto [l,h]=rt(v,digits);return {a*l,a*h};}
X sc(F v,Z const& d){v.canonicalize();assert(d%v.get_den()==0);return cv(v.get_num()*(d/v.get_den()));}
int main(){
for(int i=0;i<7;i++)p[i]=i?79*p[i-1]:1;ifstream f("input.txt");assert(f>>L);for(auto&x:Wi)f>>x;for(auto&x:Ti)f>>x;for(auto&ar:Fi)for(auto&x:ar)f>>x;for(auto&j:costP)for(auto&o:j)for(auto&x:o)f>>x;
int n,ne;size_t P,Q,EPP,EPQ;assert(f>>n>>P>>Q>>EPP>>EPQ>>ne);assert(n==3&&ne==35);
vector<int> es;for(int k=0;k<ne;k++){int e;auto& a=par[(f>>e,e)];f>>a.budget>>a.phi>>a.shift>>a.den>>a.base;for(auto&v:a.hop)f>>v;for(auto ar:{&a.cost,&a.up,&a.dn})for(auto& r:*ar)for(auto&v:r)f>>v;es.push_back(e);}
for(int e:es){auto&c=cf[e];auto&a=par[e];Z d=Z("12000000000000")*a.phi;mpz_lcm(d.get_mpz_t(),d.get_mpz_t(),a.den.get_mpz_t());c.den10=d;c.den12=d*100;
F shift(167,500);for(int j=0;j<7;j++)if(e>>j&1)shift+=F(9*wn[j],800);
c.sh10=sc(shift,c.den10);c.sh12=sc(shift,c.den12);assert(big(c.sh10)*L==a.shift*d);
for(int j=0;j<7;j++){c.w10[j]=sc(F(wn[j],200),c.den10);c.w12[j]=sc(F(wn[j],200),c.den12);
for(int r=0;r<=73;r++){auto [l1,h1]=magn(j,r,true,10);auto [l2,h2]=magn(j,r,false,10);auto [l3,h3]=magn(j,r,true,12);auto [l4,h4]=magn(j,r,false,12);
c.up10[j][r]=sc(h1,c.den10);c.dn10[j][r]=sc(h2,c.den10);c.up12[j][r]=sc(h3,c.den12);c.dn12[j][r]=sc(h4,c.den12);c.uplo[j][r]=sc(l3,c.den12);c.dnlo[j][r]=sc(l4,c.den12);assert(h3<=h1&&h4<=h2);
if(r<=70){X row=mul(c.w10[j],r);if(e>>j&1)row=add(row,sc(F(9*wn[j],800),d)-c.up10[j][r]-c.dn10[j][r]);assert(big(row)*a.den==a.cost[j][r]*d);}
}}
for(int j=0;j<6;j++)if(((e>>j)&3)==1||((e>>j)&3)==2){int ep=e^(3<<j);F h(Z(tn[j])*par[ep].phi,Z(200)*a.phi);c.hop10[j]=sc(h,c.den10);c.hop12[j]=sc(h,c.den12);assert(big(c.hop10[j])*a.den==a.hop[j]*d);}
}
vector<K> S;S.reserve(P+Q);unordered_set<K> pm;pm.reserve(P*1.2);
for(int e:es){I suff[8]{};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costP[j][(e>>j)&1],costP[j][(e>>j)&1]+71);auto rec=[&](auto&&self,int j,I b,K t)->void{if(j==7){K k=(K(e)<<49)|t;assert(pm.insert(k).second);S.push_back(k);return;}for(int r=0;r<=70;r++){I v=costP[j][(e>>j)&1][r];if(v+suff[j+1]<=b)self(self,j+1,b-v,t+p[j]*r);}};rec(rec,0,par[e].budget,0);}
assert(S.size()==P);unordered_set<K> qm;qm.reserve(Q*1.2);size_t pp=0,pq=0;
for(size_t i=0;i<P;i++)ngh(S[i],[&](K k,int,int,int){if(pm.count(k))pp++;else{pq++;if(qm.insert(k).second)S.push_back(k);}});
assert(pp==EPP&&pq==EPQ&&qm.size()==Q&&S.size()==4538035);
unordered_set<K>().swap(pm);unordered_set<K>().swap(qm);
for(K&k:S)k=pack(k);sort(S.begin(),S.end());assert(adjacent_find(S.begin(),S.end())==S.end());
// Reconstruct old graph and independently import all frozen failing keys.
unordered_set<K> old;old.reserve(S.size()*1.2);for(K k:S)old.insert(unpack(k));
vector<K> oldT;size_t ol=0,oe=0;Sha ogh;
for(K k:S){ogh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(old.count(z)){ol++;ogh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{oe++;oldT.push_back(pack(z));}});}
sort(oldT.begin(),oldT.end());oldT.erase(unique(oldT.begin(),oldT.end()),oldT.end());for(K k:oldT)ogh.add("T "+to_string(k)+"\n");string og=ogh.finish();
assert(ol==29695570&&oe==11116585&&oldT.size()==6096733&&og=="655df57c49ebe80f5f70beb6e2f3094084da5d0e7b3afbe3733ab25cb823f39a");
ifstream ff("/tmp/ap16_seven_direct_lift_peer/fail-T.tsv");string line;getline(ff,line);vector<K> Fkeys,added;unordered_set<K> addset;
while(getline(ff,line)){istringstream row(line);K k;Z lo10,d10,lo12,hi12,d12;assert(row>>k>>lo10>>d10>>lo12>>hi12>>d12);assert(lo10<0&&lo12<0&&hi12<0&&d10>0&&d12>0);assert(binary_search(oldT.begin(),oldT.end(),k));Fkeys.push_back(k);
auto offer=[&](K z){if(!old.count(z)&&addset.insert(z).second)added.push_back(pack(z));};offer(unpack(k));ngh(unpack(k),[&](K z,int,int,int){offer(z);});}
sort(added.begin(),added.end());assert(Fkeys.size()==6563&&is_sorted(Fkeys.begin(),Fkeys.end())&&adjacent_find(Fkeys.begin(),Fkeys.end())==Fkeys.end()&&added.size()==20073);
ofstream aout("added.tsv"),fout("old-fail-keys.tsv");for(K k:added)aout<<k<<"\n";for(K k:Fkeys)fout<<k<<"\n";aout.close();fout.close();
cout<<"old graph "<<og<<" F "<<Fkeys.size()<<" added "<<added.size()<<endl;
vector<K>().swap(oldT);unordered_set<K>().swap(old);unordered_set<K>().swap(addset);
S.insert(S.end(),added.begin(),added.end());sort(S.begin(),S.end());assert(S.size()==4558108&&adjacent_find(S.begin(),S.end())==S.end());
{
// Reconstruct old graph and independently import all frozen failing keys.
unordered_set<K> old;old.reserve(S.size()*1.2);for(K k:S)old.insert(unpack(k));
vector<K> oldT;size_t ol=0,oe=0;Sha ogh;
for(K k:S){ogh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(old.count(z)){ol++;ogh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{oe++;oldT.push_back(pack(z));}});}
sort(oldT.begin(),oldT.end());oldT.erase(unique(oldT.begin(),oldT.end()),oldT.end());for(K k:oldT)ogh.add("T "+to_string(k)+"\n");string og=ogh.finish();
assert(ol==29836340&&oe==11125332&&oldT.size()==6086191&&og=="4a8a0adee35719d2ca3ab1067e72f84932dcc00c80311b4305e29da434ec882f");
ifstream ff("/tmp/ap16_seven_targeted_boundary_peer/fail-T.tsv");string line;getline(ff,line);vector<K> Fkeys,added;unordered_set<K> addset;
while(getline(ff,line)){istringstream row(line);K k;Z lo10,d10,lo12,hi12,d12;assert(row>>k>>lo10>>d10>>lo12>>hi12>>d12);assert(lo10<0&&lo12<0&&hi12<0&&d10>0&&d12>0);assert(binary_search(oldT.begin(),oldT.end(),k));Fkeys.push_back(k);
auto offer=[&](K z){if(!old.count(z)&&addset.insert(z).second)added.push_back(pack(z));};offer(unpack(k));ngh(unpack(k),[&](K z,int,int,int){offer(z);});}
sort(added.begin(),added.end());assert(Fkeys.size()==388&&is_sorted(Fkeys.begin(),Fkeys.end())&&adjacent_find(Fkeys.begin(),Fkeys.end())==Fkeys.end()&&added.size()==1736);
ofstream aout("added2.tsv"),fout("old-fail-keys2.tsv");for(K k:added)aout<<k<<"\n";for(K k:Fkeys)fout<<k<<"\n";aout.close();fout.close();
cout<<"old graph "<<og<<" F "<<Fkeys.size()<<" added "<<added.size()<<endl;
vector<K>().swap(oldT);unordered_set<K>().swap(old);unordered_set<K>().swap(addset);
S.insert(S.end(),added.begin(),added.end());sort(S.begin(),S.end());assert(S.size()==4559844&&adjacent_find(S.begin(),S.end())==S.end());
}
{
// Reconstruct old graph and independently import all frozen failing keys.
unordered_set<K> old;old.reserve(S.size()*1.2);for(K k:S)old.insert(unpack(k));
vector<K> oldT;size_t ol=0,oe=0;Sha ogh;
for(K k:S){ogh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(old.count(z)){ol++;ogh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{oe++;oldT.push_back(pack(z));}});}
sort(oldT.begin(),oldT.end());oldT.erase(unique(oldT.begin(),oldT.end()),oldT.end());for(K k:oldT)ogh.add("T "+to_string(k)+"\n");string og=ogh.finish();
assert(ol==29847132&&oe==11127886&&oldT.size()==6086069&&og=="ad10b79fbd6fc33b28727978d9c6c9c7682ed8e5348c3728a19a713d6678c09a");
ifstream ff("/tmp/ap16_seven_boundary_buffer2_peer/fail-T.tsv");string line;getline(ff,line);vector<K> Fkeys,added;unordered_set<K> addset;
while(getline(ff,line)){istringstream row(line);K k;Z lo10,d10,lo12,hi12,d12;assert(row>>k>>lo10>>d10>>lo12>>hi12>>d12);assert(lo10<0&&lo12<0&&hi12<0&&d10>0&&d12>0);assert(binary_search(oldT.begin(),oldT.end(),k));Fkeys.push_back(k);
auto offer=[&](K z){if(!old.count(z)&&addset.insert(z).second)added.push_back(pack(z));};offer(unpack(k));ngh(unpack(k),[&](K z,int,int,int){offer(z);ngh(z,[&](K zz,int,int,int){offer(zz);});});}
sort(added.begin(),added.end());assert(Fkeys.size()==56&&is_sorted(Fkeys.begin(),Fkeys.end())&&adjacent_find(Fkeys.begin(),Fkeys.end())==Fkeys.end()&&added.size()==1136);
ofstream aout("added3.tsv"),fout("old-fail-keys3.tsv");for(K k:added)aout<<k<<"\n";for(K k:Fkeys)fout<<k<<"\n";aout.close();fout.close();
cout<<"old graph "<<og<<" F "<<Fkeys.size()<<" added "<<added.size()<<endl;
vector<K>().swap(oldT);unordered_set<K>().swap(old);unordered_set<K>().swap(addset);
S.insert(S.end(),added.begin(),added.end());sort(S.begin(),S.end());assert(S.size()==4560980&&adjacent_find(S.begin(),S.end())==S.end());
}
{
// Reconstruct old graph and independently import all frozen failing keys.
unordered_set<K> old;old.reserve(S.size()*1.2);for(K k:S)old.insert(unpack(k));
vector<K> oldT;size_t ol=0,oe=0;Sha ogh;
for(K k:S){ogh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(old.count(z)){ol++;ogh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{oe++;oldT.push_back(pack(z));}});}
sort(oldT.begin(),oldT.end());oldT.erase(unique(oldT.begin(),oldT.end()),oldT.end());for(K k:oldT)ogh.add("T "+to_string(k)+"\n");string og=ogh.finish();
assert(ol==29854232&&oe==11129808&&oldT.size()==6086033&&og=="777e64b257f03c290d6c9a461be8639fd9fbc792ab1b4f0a606e6c8488b0ba1d");
ifstream ff("/tmp/ap16_seven_boundary_buffer3_peer/fail-T.tsv");string line;getline(ff,line);vector<K> Fkeys,added;unordered_set<K> addset;
while(getline(ff,line)){istringstream row(line);K k;Z lo10,d10,lo12,hi12,d12;assert(row>>k>>lo10>>d10>>lo12>>hi12>>d12);assert(lo10<0&&lo12<0&&hi12<0&&d10>0&&d12>0);assert(binary_search(oldT.begin(),oldT.end(),k));Fkeys.push_back(k);
}
// Complete breadth-first union: visited includes ALL vertices, even old S.
unordered_set<K> visited;vector<K> frontier;
for(K k:Fkeys){K z=unpack(k);assert(visited.insert(z).second);frontier.push_back(z);}
int exp[4]={134,612,2254,7130};
for(int h=0;h<4;h++){vector<K> next;for(K z:frontier)ngh(z,[&](K zz,int,int,int){if(visited.insert(zz).second)next.push_back(zz);});assert(next.size()==exp[h]);cout<<"radius4 layer "<<h+1<<" "<<next.size()<<endl;frontier.swap(next);}
for(K z:visited)if(!old.count(z))added.push_back(pack(z));
sort(added.begin(),added.end());assert(Fkeys.size()==18&&is_sorted(Fkeys.begin(),Fkeys.end())&&adjacent_find(Fkeys.begin(),Fkeys.end())==Fkeys.end()&&added.size()==4093);
ofstream aout("added4.tsv"),fout("old-fail-keys4.tsv");for(K k:added)aout<<k<<"\n";for(K k:Fkeys)fout<<k<<"\n";aout.close();fout.close();
cout<<"old graph "<<og<<" F "<<Fkeys.size()<<" added "<<added.size()<<endl;
vector<K>().swap(oldT);unordered_set<K>().swap(old);unordered_set<K>().swap(addset);
S.insert(S.end(),added.begin(),added.end());sort(S.begin(),S.end());assert(S.size()==4565073&&adjacent_find(S.begin(),S.end())==S.end());
}
{
// Reconstruct old graph and independently import all frozen failing keys.
unordered_set<K> old;old.reserve(S.size()*1.2);for(K k:S)old.insert(unpack(k));
vector<K> oldT;size_t ol=0,oe=0;Sha ogh;
for(K k:S){ogh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(old.count(z)){ol++;ogh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{oe++;oldT.push_back(pack(z));}});}
sort(oldT.begin(),oldT.end());oldT.erase(unique(oldT.begin(),oldT.end()),oldT.end());for(K k:oldT)ogh.add("T "+to_string(k)+"\n");string og=ogh.finish();
assert(ol==29879578&&oe==11137920&&oldT.size()==6085916&&og=="501ec53f3bf02c0f0e00db4a4ad8a25e37866888ad5742d1c678c7a0ca72cea2");
ifstream ff("/tmp/ap16_seven_boundary_buffer4_peer/fail-T.tsv");string line;getline(ff,line);vector<K> Fkeys,added;unordered_set<K> addset;
while(getline(ff,line)){istringstream row(line);K k;Z lo10,d10,lo12,hi12,d12;assert(row>>k>>lo10>>d10>>lo12>>hi12>>d12);assert(lo10<0&&lo12<0&&hi12<0&&d10>0&&d12>0);assert(binary_search(oldT.begin(),oldT.end(),k));Fkeys.push_back(k);
}
// Complete breadth-first union: visited includes ALL vertices, even old S.
unordered_set<K> visited;vector<K> frontier;
for(K k:Fkeys){K z=unpack(k);assert(visited.insert(z).second);frontier.push_back(z);}
int exp[8]={66,324,1244,4026,11371,28598,64518,132596};
for(int h=0;h<8;h++){vector<K> next;for(K z:frontier)ngh(z,[&](K zz,int,int,int){if(visited.insert(zz).second)next.push_back(zz);});assert(next.size()==exp[h]&&visited.size()<=2000000);cout<<"radius8 layer "<<h+1<<" "<<next.size()<<endl;frontier.swap(next);}
assert(visited.size()==242751);for(K z:visited)if(!old.count(z))added.push_back(pack(z));assert(added.size()<=500000);
sort(added.begin(),added.end());assert(Fkeys.size()==8&&is_sorted(Fkeys.begin(),Fkeys.end())&&adjacent_find(Fkeys.begin(),Fkeys.end())==Fkeys.end()&&added.size()==138753);
ofstream aout("added5.tsv"),fout("old-fail-keys5.tsv");for(K k:added)aout<<k<<"\n";for(K k:Fkeys)fout<<k<<"\n";aout.close();fout.close();
cout<<"old graph "<<og<<" F "<<Fkeys.size()<<" added "<<added.size()<<endl;
vector<K>().swap(oldT);unordered_set<K>().swap(old);unordered_set<K>().swap(addset);
S.insert(S.end(),added.begin(),added.end());sort(S.begin(),S.end());assert(S.size()==4703826&&adjacent_find(S.begin(),S.end())==S.end());
}
unordered_map<K,U> sm;sm.reserve(S.size()*1.2);vector<I> m;m.reserve(S.size());ifstream wf("/tmp/ap16_seven_boundary_buffer5/witness.tsv");
for(U i=0;i<S.size();i++){K k;I z;assert(wf>>k>>z&&k==S[i]&&z>0);m.push_back(z);assert(sm.emplace(unpack(k),i).second);}string eol;assert(!(wf>>eol));
vector<K> T;T.reserve(12000000);size_t links=0,ext=0;Sha gh;
for(K k:S){gh.add("S "+to_string(k)+"\n");ngh(unpack(k),[&](K z,int kind,int j,int r){if(sm.count(z)){links++;gh.add("E "+to_string(k)+" "+to_string(pack(z))+" "+to_string(kind)+" "+to_string(j)+" "+to_string(r)+"\n");}else{ext++;T.push_back(pack(z));}});}
sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());for(K k:T)gh.add("T "+to_string(k)+"\n");cout<<"census "<<P<<" "<<Q<<" "<<S.size()<<" "<<T.size()<<" "<<pp<<" "<<pq<<" "<<links<<" "<<ext<<" graph "<<gh.finish()<<endl;
struct Min{bool seen=false;X v;K key;};array<array<Min,128>,3> mins;
auto rows=[&](vector<K>const&ks,bool inside){for(auto&ar:mins)for(auto&m:ar)m.seen=false;size_t bad10=0,bad12=0,neg12=0,both=0,unionf=0;ofstream out(inside?"fail-S.tsv":"fail-T.tsv");out<<"key\tlower10_num\tden10\tlower12_num\tupper12_num\tden12\n";
for(size_t i=0;i<ks.size();i++){K packed=ks[i],k=unpack(packed);int e=k>>49;auto& c=cf[e];auto o=decode(k);I mi=inside?m[i]:BASE;X d10=c.sh10,d12=c.sh12;for(int j=0;j<7;j++){d10=add(d10,mul(c.w10[j],o[j]));d12=add(d12,mul(c.w12[j],o[j]));}
X r10=mul(d10,mi),r12=mul(d12,mi),u12=r12;
ngh(k,[&](K kk,int kind,int j,int r){auto it=sm.find(kk);I mj=it==sm.end()?BASE:m[it->second];X a10=kind==0?c.hop10[j]:kind==1?c.dn10[j][r]:c.up10[j][r],a12=kind==0?c.hop12[j]:kind==1?c.dn12[j][r]:c.up12[j][r],al=kind==0?c.hop12[j]:kind==1?c.dnlo[j][r]:c.uplo[j][r];
r10=add(r10,-mul(a10,mj));r12=add(r12,-mul(a12,mj));u12=add(u12,-mul(al,mj));});
assert(r12>=mul(r10,100)&&r12<=u12);
bad10+=r10<=0;bad12+=r12<=0;neg12+=u12<0;both+=(r10<=0&&r12<=0);unionf+=(r10<=0||r12<=0);
if(r10<=0||r12<=0)out<<packed<<"\t"<<fmt(r10)<<"\t"<<c.den10<<"\t"<<fmt(r12)<<"\t"<<fmt(u12)<<"\t"<<c.den12<<"\n";
array<X,3> vals{r10,r12,u12};for(int h=0;h<3;h++){auto& mn=mins[h][e];if(!mn.seen||vals[h]<mn.v){mn.seen=true;mn.v=vals[h];mn.key=packed;}}
}
cout<<(inside?"S":"T")<<" rows "<<ks.size()<<" bad10 "<<bad10<<" bad12 "<<bad12<<" trueNegative12 "<<neg12<<" overlap "<<both<<" union "<<unionf<<endl;
for(int h=0;h<3;h++){bool init=false;Z num,den;K k=0;for(int e:es){auto& mn=mins[h][e];if(!mn.seen)continue;Z x=big(mn.v),d=h==0?cf[e].den10:cf[e].den12;if(!init||x*den<num*d||(x*den==num*d&&mn.key<k)){init=true;num=x;den=d;k=mn.key;}}assert(init);cout<<"min "<<(inside?"S":"T")<<" "<<h<<" "<<num<<" "<<den<<" "<<k<<endl;}
};rows(S,true);rows(T,false);
}
