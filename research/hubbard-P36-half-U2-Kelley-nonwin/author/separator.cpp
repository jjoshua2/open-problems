#define main previous_envelope_main
#include "envelope.cpp"
#undef main
// Each row: 57 integer B entries; E, h id, previous exact W archived separately.
using Cut=array<int64_t,57>;
int energy(const array<int,9>& h){int E=0;for(int j=0;j<9;j++)E+=(j-4)*h[j];return E;}
Cut diagonal(const array<int,9>&h){
 Cut b{};int E=energy(h);
 b[eneidx(E)]=360*E+10764;
 for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(h[i]&&(deg[j]-h[j]))b[eneidx(E+j-i)]-=10*h[i]*(deg[j]-h[j]);
 return b;
}
void checkcut(const Cut&b){for(auto x:b)req(x>-(1<<20)&&x<(1<<20),"cut coefficient guard");}
I128 dotcut(const Cut&b,const array<int64_t,57>&q){I128 w=0;for(int i=0;i<57;i++)w+=(I128)b[i]*q[i];return w;}
void printcut(ostream&f,const Cut&b){for(auto x:b)f<<'\t'<<x;}
void check_histfile(){
 ifstream f("histograms.tsv");for(auto&h:hs){int E;f>>E;req(bool(f)&&E==energy(h),"literal hist energy");for(auto x:h){int y;f>>y;req(bool(f)&&x==y,"literal hist");}}int x;req(!(f>>x),"hist EOF");
}
void init(){
 set<Cut>seen;array<int,57>first;first.fill(-1);
 for(int h=0;h<HROWS;h++){int i=eneidx(energy(hs[h]));if(first[i]<0)first[i]=h;}
 ofstream f("initial.tsv");for(int i=0;i<57;i++){int h=first[i];req(h>=0,"all energies");auto b=diagonal(hs[h]);checkcut(b);req(seen.insert(b).second,"initial duplicate");f<<i-28<<'\t'<<h<<'\t'<<"DIAG";printcut(f,b);f<<'\n';}req(bool(f),"initial write");cout<<"Initial lex diagonal exact rows "<<seen.size()<<endl;
}
void separate(string qpath,string priorpath,string outpath,string rowpath){
 array<int64_t,57>q;ifstream qf(qpath);for(auto &n:q){qf>>n;req(bool(qf),"q input");req(n>=(1LL<<10)&&n<=(1LL<<60),"q positivity and bounds");}int64_t extra;req(!(qf>>extra)&&q[0]==(1LL<<40),"q normalization");
 set<Cut>seen;ifstream cf(priorpath);req(bool(cf),"master input");while(true){Cut b;cf>>b[0];if(!cf)break;for(int i=1;i<57;i++){cf>>b[i];req(bool(cf),"master row");}checkcut(b);req(seen.insert(b).second,"master unique");}req(cf.eof()&&seen.size()>=57&&seen.size()<=14193,"master count");
 array<vector<pair<I128,int>>,57> neg;I128 mn=(I128)1<<120,mx=-mn;int mi=-1;uint64_t negatives=0,zeros=0,terms=0;
 ofstream rows(rowpath);req(bool(rows),"rows output");
 for(int j=0;j<HROWS;j++){
  auto&h=hs[j];int E=energy(h);auto b=diagonal(h);I128 w=dotcut(b,q);
  for(auto&m:mot){int k=m.envelope[hindex(m,h)];if(!k)continue;auto[x,y,u,v]=m.e;I128 z=(I128)q[eneidx(E+u-x)]+q[eneidx(E+v-y)]-q[eneidx(E+v-x)]-q[eneidx(E+u-y)];if(z<0)z=-z;w-=(I128)10*k*z;terms++;}
  if(w<mn){mn=w;mi=j;}mx=max(mx,w);zeros+=w==0;
  if(w<0){negatives++;neg[eneidx(E)].push_back({w,j});}
  rows<<j<<'\t'<<dec(w)<<'\n';
 }
 req(bool(rows)&&terms==8840930,"complete separation rows");
 ofstream f(outpath);req(bool(f),"cuts output");int added=0;
 for(int i=0;i<57;i++){
  sort(neg[i].begin(),neg[i].end());int selected=0;
  for(auto [w,j]:neg[i]){
   if(selected==8)break;
   auto&h=hs[j];int E=energy(h);req(E==i-28,"shell grouping");auto b=diagonal(h);
   for(auto&m:mot){int k=m.envelope[hindex(m,h)];if(!k)continue;auto[x,y,u,v]=m.e;int a=eneidx(E+u-x),bb=eneidx(E+v-y),c=eneidx(E+v-x),d=eneidx(E+u-y);I128 z=(I128)q[a]+q[bb]-q[c]-q[d];int64_t vcoef=10LL*k*(z>=0?1:-1);b[a]-=vcoef;b[bb]-=vcoef;b[c]+=vcoef;b[d]+=vcoef;}
   checkcut(b);req(dotcut(b,q)==w,"exact cut equality");
   if(!seen.insert(b).second)continue;
   f<<E<<'\t'<<j<<'\t'<<dec(w);printcut(f,b);f<<'\n';selected++;added++;
  }
 }
 req(bool(f)&&added<=456,"bounded cuts");
 cout<<"EXACT rows "<<HROWS<<" positive_bounds 1 motif_terms "<<terms<<" min "<<dec(mn)<<" max "<<dec(mx)<<" negative "<<negatives<<" zero "<<zeros<<" argmin "<<mi<<" added "<<added<<" elapsed "<<elapsed()<<endl;
 cout<<(negatives==0?"EXACT FULL PASS":added?"EXACT NEED CUTS":"EXACT DUPLICATE STALL")<<endl;
}
int main(int argc,char**argv){try{makeMotifs();readEnvelope();check_histfile();req(argc>=2,"mode");string a=argv[1];if(a=="init"){req(argc==2,"init params");init();}else if(a=="separate"){req(argc==6,"separation params");separate(argv[2],argv[3],argv[4],argv[5]);}else throw runtime_error("mode");return 0;}catch(exception&e){cerr<<"STOP "<<e.what()<<endl;return 1;}}
