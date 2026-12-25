#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cassert>
#include <cstdint>
#include <string>
using namespace std;using D=array<uint16_t,14>;using P=array<int,3>;using Key=array<uint16_t,12>;
int norm(P p){return p[0]*p[0]+p[1]*p[1]+p[2]*p[2];}
struct Entry{Key k;uint32_t idx;uint16_t a,b;int8_t s;};
double dot(const vector<double>&x,const vector<double>&y){long double s=0;for(size_t i=0;i<x.size();i++)s+=(long double)x[i]*y[i];return s;}
int main(int argc,char**argv){
 assert(argc==6);int C=atoi(argv[1]),m=sqrt(C),steps=atoi(argv[3]);double ad=atof(argv[4]),ah=atof(argv[5]);vector<P> k;
 for(int x=-m;x<=m;x++)for(int y=-m;y<=m;y++)for(int z=-m;z<=m;z++)if(norm({x,y,z})<=C)k.push_back({x,y,z});
 sort(k.begin(),k.end(),[](P a,P b){return make_pair(norm(a),a)<make_pair(norm(b),b);});int K=k.size();
 vector<uint16_t> dist(K*K);for(int i=0;i<K;i++)for(int j=0;j<K;j++){auto a=k[i],b=k[j];dist[i*K+j]=norm({a[0]-b[0],a[1]-b[1],a[2]-b[2]});}
 auto diff=[&](int i,int j){return dist[(i%K)*K+(j%K)];};auto same=[&](int i,int j){return i/K==j/K;};
 double pi=acos(-1),L=cbrt(4*pi*14/3)*.8,tcoef=2*pi*pi/(L*L),vcoef=1/(pi*L);
 vector<D> st;vector<double> c,diag;set<D> unique;ifstream f(argv[2]);int64_t c0,c1;
 while(f>>c0){assert(f>>c1&&!(c0&&c1));D d;int up=0,ts=0,rank=0;P mom={};
  for(auto &x:d){int z;assert(f>>z&&z>=0&&z<2*K);x=z;up+=(z<K);rank+=(z%K>=7);auto p=k[z%K];ts+=norm(p);for(int h=0;h<3;h++)mom[h]+=p[h];}
  assert(is_sorted(d.begin(),d.end())&&adjacent_find(d.begin(),d.end())==d.end());assert(up==7&&norm(mom)==0);assert(unique.insert(d).second);
  double e=ts*tcoef;for(int i=0;i<14;i++)for(int j=i+1;j<14;j++)if(same(d[i],d[j]))e-=vcoef/diff(d[i],d[j]);
  diag.push_back(e);st.push_back(d);c.push_back((c0+c1*(rank==2?ad:ah))/1.e12);
 }
 unique.clear();vector<Entry> ent;ent.reserve(st.size()*91);
 for(uint32_t idx=0;idx<st.size();idx++){auto &d=st[idx];
  for(int i=0;i<14;i++)for(int j=i+1;j<14;j++){Entry e{};e.idx=idx;e.a=d[i];e.b=d[j];e.s=((i+j-1)&1)?-1:1;int p=0;for(int t=0;t<14;t++)if(t!=i&&t!=j)e.k[p++]=d[t];ent.push_back(e);}
 }
 sort(ent.begin(),ent.end(),[](Entry const&a,Entry const&b){return a.k<b.k;});
 vector<pair<size_t,size_t>>groups;
 for(size_t i=0,j;i<ent.size();i=j){j=i+1;while(j<ent.size()&&ent[i].k==ent[j].k)j++;if(j-i>1)groups.push_back({i,j});}
 cerr<<"states "<<st.size()<<" groups "<<groups.size()<<"\n";
 auto apply=[&](const vector<double>&u){
  vector<double>out(u.size());for(size_t i=0;i<u.size();i++)out[i]=diag[i]*u[i];
  for(auto g:groups)for(size_t t=g.first;t<g.second;t++)for(size_t q=t+1;q<g.second;q++){
   auto&a=ent[t];auto&b=ent[q];int d=same(a.a,b.a)&&same(a.b,b.b)?diff(a.a,b.a):0,e=same(a.a,b.b)&&same(a.b,b.a)?diff(a.a,b.b):0;if(d==e)continue;
   double v=vcoef*a.s*b.s*((d?1./d:0)-(e?1./e:0));out[a.idx]+=v*u[b.idx];out[b.idx]+=v*u[a.idx];
  }
  return out;
 };
 double cn=sqrt(dot(c,c));for(auto&x:c)x/=cn;auto Hc=apply(c);
 for(int it=0;it<=steps;it++){
  double E=dot(c,Hc);vector<double> r(c.size());long double residual2=0.;
  for(size_t i=0;i<c.size();i++){double a=Hc[i]-E*c[i];residual2+=(long double)a*a;r[i]=-a/max(1.,diag[i]-E);}
  cerr<<"iter "<<it<<" energy "<<setprecision(13)<<E/14-2.837297479480619/(2*L)<<" residual "<<sqrt(residual2)/14<<"\n";
  if(it==steps)break;
  double cr=dot(c,r);for(size_t i=0;i<c.size();i++)r[i]-=cr*c[i];double rn=sqrt(dot(r,r));if(rn<1e-14)break;for(auto&x:r)x/=rn;
  auto Hr=apply(r);double b=dot(c,Hr),d=dot(r,Hr);if(abs(b)<1e-16)break;
  double delta=(d-E)/2,emin=E+delta-hypot(delta,b),y=(emin-E)/b,x=1/sqrt(1+y*y);y*=x;
  assert(emin<=E+1e-10);
  for(size_t i=0;i<c.size();i++){c[i]=x*c[i]+y*r[i];Hc[i]=x*Hc[i]+y*Hr[i];}
 }
 for(size_t i=0;i<st.size();i++){cout<<llround(c[i]*1.e12)<<" 0";for(int x:st[i])cout<<" "<<x;cout<<"\n";}
}
