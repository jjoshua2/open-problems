#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using I=int64_t;using X=__int128_t;using U=uint64_t;
constexpr I Q=2000000000000LL;
constexpr int k=5,M=8,P=59049,R=100000,S=12000;
constexpr I W[5]={1200,3000,3600,3000,1200},D[5]={300,8100,15600,8100,300},T[4]={2000,4000,4000,2000};
int st[5]={1,9,81,729,6561};
string sx(X x){if(!x)return "0";bool n=x<0;if(n)x=-x;string s;while(x){s+='0'+x%10;x/=10;}if(n)s+='-';reverse(s.begin(),s.end());return s;}
struct E{int a,b;array<int,5> n;vector<pair<int,int>> edges;I diag;};
vector<E> es;map<pair<int,int>,int> idx;vector<I> q;U rows=0,tails=0,bad=0;X globalMin=(X(1)<<126);int which=-1,where=-1;
array<int,5> digits(int p){array<int,5> m{};for(int j=0;j<5;j++){m[j]=p%10;p/=10;}assert(!p);return m;}
int clamp(array<int,5> m){int z=0;for(int j=0;j<5;j++)z+=min(m[j],8)*st[j];return z;}
X rr(int e,array<int,5> m,int z){auto& a=es[e];size_t p=size_t(e)*P+z;I v=q[p];X diag=a.diag;for(int j=0;j<5;j++)diag+=5*W[j]*m[j];X num=2*diag*v;
 for(auto [h,x]:a.edges)num-=X(2)*T[x]*q[size_t(h)*P+z];
 for(int j=0;j<5;j++)if(a.n[j]){
  X up=m[j]<M?q[p+st[j]]:X(2)*v;
  X down=m[j]==0?0:m[j]<=M?X(2)*m[j]*q[p-st[j]]:X(m[j])*v;
  num-=X(4)*W[j]*a.n[j]*(2*up+down);
 }
 assert(num>=-X(11836000)*10000000000000000LL&&num<=X(11836000)*10000000000000000LL);
 return num;
}
mpz_class big(X n){
 bool neg=n<0; __uint128_t u=neg?-n:n;
 uint64_t a[2]={uint64_t(u),uint64_t(u>>64)};mpz_class z;
 mpz_import(z.get_mpz_t(),2,-1,8,0,0,a);return neg?-z:z;
}
X floordiv(X a,X b){assert(b>0);X q=a/b,r=a%b;return q-(r<0);}
bool lower_ratio(X n,X d,X oldn,X oldd,X tick,X oldtick){
 if(tick!=oldtick)return tick<oldtick;
 // Exact GMP cross-products only for equal directed ticks. Different ticks imply strict order.
 return big(n)*big(oldd)<big(oldn)*big(d);
}
void verify(int e,ofstream& out,ofstream& ratios){X mn=(X(1)<<126);int arg=-1;U nbad=0,nt=0; X rn=0,rd=1,rt=0;int ra=-1;
 for(int p=0;p<R;p++){auto m=digits(p);int z=clamp(m);I v=q[size_t(e)*P+z];X r=rr(e,m,z),margin=1000*r+X(287)*2*S*v;
  assert(margin>0);assert(r>=-X(3436000)*10000000000000000LL&&r<=X(3436000)*10000000000000000LL);
 X den=X(2)*S*v;X tick=floordiv(r*Q,den);
 assert(tick*den<=r*Q&&r*Q<(tick+1)*den);
 if(ra<0||lower_ratio(r,den,rn,rd,tick,rt)){rn=r;rd=den;rt=tick;ra=p;}
  if(margin<mn){mn=margin;arg=p;}nbad+=margin<0;
  if(find(m.begin(),m.end(),M+1)!=m.end()){auto mm=m;X expect=0;for(int j=0;j<5;j++)if(m[j]==M+1){mm[j]+=(j+2)*7;expect+=X(2)*W[j]*(5-2*es[e].n[j])*(mm[j]-m[j])*v;}assert(expect>0&&rr(e,mm,z)-r==expect);nt++;}
 }
 if(mn<globalMin){globalMin=mn;which=e;where=arg;}rows+=R;tails+=nt;bad+=nbad;
 assert(ra>=0&&rt>=-574000000000LL&&rt<=31000000000000LL);
 assert(floordiv(rn*Q,rd)==rt);
 ratios<<e<<'\t'<<es[e].a<<'\t'<<es[e].b<<'\t'<<sx(rn)<<'\t'<<sx(rd)<<'\t'<<ra<<'\t'<<sx(rt)<<'\t'<<R<<'\n';
 out<<e<<'\t'<<es[e].a<<'\t'<<es[e].b<<'\t'<<sx(mn)<<'\t'<<arg<<'\t'<<nbad<<'\t'<<nt<<'\n';
}
int main(int argc,char**argv){ assert(argc==3);int dn=atoi(argv[1]);assert(dn==2||dn==3);
 for(int a=0;a<32;a++)if(popcount((unsigned)a)==2)for(int b=0;b<32;b++)if(popcount((unsigned)b)==dn){E e{};e.a=a;e.b=b;for(int j=0;j<5;j++){e.n[j]=(a>>j&1)+(b>>j&1);assert(16*W[j]*e.n[j]*e.n[j]%5==0);e.diag+=16*W[j]*e.n[j]*e.n[j]/5+D[j]*(e.n[j]==1);}idx[{a,b}]=es.size();es.push_back(e);}
 assert(es.size()==100);U ed=0;
 for(auto&e:es){int full=e.a+(e.b<<5);vector<int> occ;for(int i=0;i<10;i++)if(full>>i&1)occ.push_back(i);
  for(int z:{0,5})for(int j=0;j<4;j++){int i=z+j,t=i+1;if(bool(full>>i&1)==bool(full>>t&1))continue;int frm=full>>i&1?i:t,to=frm==i?t:i;auto v=occ;auto it=find(v.begin(),v.end(),frm);assert(it!=v.end());int sign=(it-v.begin())%2;v.erase(it);it=lower_bound(v.begin(),v.end(),to);sign+=(it-v.begin())%2;v.insert(it,to);assert(sign%2==0);int s=0;for(int x:v)s|=1<<x;assert(s==full^(1<<i)^(1<<t));e.edges.emplace_back(idx.at({s&31,s>>5}),j);ed++;}
 }
 for(int i=0;i<100;i++)for(auto[j,b]:es[i].edges)assert(find(es[j].edges.begin(),es[j].edges.end(),pair{i,b})!=es[j].edges.end());
 q.resize(100*P);ifstream f(argv[2],ios::binary);f.read((char*)q.data(),q.size()*8);assert(f.gcount()==(long long)q.size()*8&&f.peek()==EOF);I minq=*min_element(q.begin(),q.end()),maxq=*max_element(q.begin(),q.end());assert(minq>0&&maxq==10000000000000000LL);
 auto start=chrono::steady_clock::now();auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 ofstream o("rows.tsv"),rrout("ratio.tsv");int a=idx.at({3,dn==2?3:7}),b=idx.at({10,dn==2?5:21});verify(a,o,rrout);double t1=elapsed();verify(b,o,rrout);double t2=elapsed()-t1;double forecast=2*max(t1,t2)*98+120;
 cout<<"fixed exact rows "<<t1<<" "<<t2<<" forecast "<<forecast<<" elapsed "<<elapsed()<<endl;
 ofstream fo("forecast.json");fo<<"{\"first\":"<<t1<<",\"heavy\":"<<t2<<",\"forecast\":"<<forecast<<"}\n";fo.close();assert(forecast+elapsed()<atof(getenv("REMAIN_SECONDS")));
 for(int e=0;e<100;e++)if(e!=a&&e!=b)verify(e,o,rrout);o.close();rrout.close();assert(rows==10000000&&tails==4095100&&bad==0);
 ofstream r("rows.json");r<<"{\"rows\":"<<rows<<",\"tails\":"<<tails<<",\"bad\":"<<bad<<",\"minMargin\":\""<<sx(globalMin)<<"\",\"minE\":"<<which<<",\"minIndex\":"<<where<<",\"minQ\":"<<minq<<",\"maxQ\":"<<maxq<<",\"directedElectronicEdges\":"<<ed<<"}\n";
 cout<<"exact rows "<<rows<<" tail controls "<<tails<<" minimum "<<sx(globalMin)<<" at "<<which<<" "<<where<<" elapsed "<<elapsed()<<endl;
}
