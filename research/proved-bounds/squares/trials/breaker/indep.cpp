// Independent expansion of sum c_ijr <Oi^+ T_r Oj> etc. No code shared with words.cpp.
// A string is i^p X^x Z^z on bit masks. Moments: sorted pair list, canonical over images with a site at 0.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <complex>
using namespace std; typedef uint64_t u; typedef long double ld;
int L,N; int img[8][64][64]; // img[g][s0][s]: point op g, then translate so that s0 -> 0
struct S{double c;int p;u x,z;}; typedef vector<S> Op;
S mul(const S&a,const S&b){return {a.c*b.c,(a.p+b.p+2*(__builtin_popcountll(a.z&b.x)&1))&3,a.x^b.x,a.z^b.z};}
bool anti(const S&a,const S&b){return (__builtin_popcountll(a.z&b.x)+__builtin_popcountll(a.x&b.z))&1;}
Op dag(Op o){for(auto&s:o){s.p=(4-s.p+2*(__builtin_popcountll(s.x&s.z)&1))&3;}return o;}
u canon(const int*q,int k){u best=~0ull;for(int o=0;o<2*k;o++)for(int g=0;g<8;g++){const int*m=img[g][q[o]];int e[4];
  for(int i=0;i<k;i++){int a=m[q[2*i]],b=m[q[2*i+1]];e[i]=a<b?a*N+b:b*N+a;}sort(e,e+k);u v=k;for(int i=0;i<k;i++)v=v*(N*N)+e[i];best=min(best,v);}return best;}
unordered_map<u,u> memo; 
struct T{map<u,ld> re; ld im=0, imabs=0;};
void pairup(vector<int> v[3],int*out,int k,ld c,map<u,ld>&t){
  int a=0;while(a<3&&v[a].empty())a++; if(a==3){t[k?canon(out,k):0]+=c;return;}
  auto w=v[a]; for(size_t j=1;j<w.size();j++){vector<int> r;for(size_t i=1;i<w.size();i++)if(i!=j)r.push_back(w[i]);
    v[a]=r;out[2*k]=w[0];out[2*k+1]=w[j];pairup(v,out,k+1,c,t);} v[a]=w;}
map<u,ld> cur; ld imag_total=0; long nstr=0;
unordered_map<u,ld> total;
void expect(const S&s,ld f){ u y=s.x&s.z,x=s.x&~s.z,z=s.z&~s.x; if((__builtin_popcountll(x)|__builtin_popcountll(y)|__builtin_popcountll(z))&1)return;
  nstr++; int p=(s.p-__builtin_popcountll(y))&3; if(p&1){imag_total+=fabsl(f*s.c);return;} // i^p X^xZ^z = i^(p-#y) * Hermitian string
  vector<int> v[3];u m[3]={x,y,z};for(int a=0;a<3;a++)for(int i=0;i<N;i++)if(m[a]>>i&1)v[a].push_back(i);
  if(v[0].size()+v[1].size()+v[2].size()>8)abort(); int out[8];pairup(v,out,0,p==2?-f*s.c:f*s.c,cur);}
int main(int c,char**a){FILE*f=fopen(a[1],"rb");auto I=[&]{int32_t v;if(fread(&v,4,1,f)!=1)abort();return (int)v;};auto D=[&]{double v;if(fread(&v,8,1,f)!=1)abort();return v;};
 L=I();N=L*L;auto rd=[&]{Op o(I());for(auto&s:o){s.c=D();s.p=I();if(fread(&s.x,8,1,f)!=1||fread(&s.z,8,1,f)!=1)abort();}return o;};
 for(int g=0;g<8;g++)for(int s0=0;s0<N;s0++)for(int s=0;s<N;s++){auto pt=[&](int t,int&X,int&Y){int x=t/L,y=t%L;if(g&1)x=(L-x)%L;if(g&2)y=(L-y)%L;if(g&4)swap(x,y);X=x;Y=y;};int x0,y0,x,y;pt(s0,x0,y0);pt(s,x,y);img[g][s0][s]=((x-x0+L)%L)*L+(y-y0+L)%L;}
 Op H=rd(); auto comm=[&](const Op&o){Op r;for(auto&h:H)for(auto&s:o)if(anti(h,s)){S t=mul(h,s);t.c*=2;r.push_back(t);}return r;};
 int nb=I(); for(int B=0;B<nb;B++){int kind=I(),n=I();long before=nstr;vector<Op> o(n*N);for(auto&q:o)q=rd();
   vector<Op> com;if(kind){com.resize(n*N);for(int i=0;i<n*N;i++)com[i]=comm(o[i]);}
   for(int i=0;i<n;i++){Op A=dag(o[i*N]),CA;if(kind)CA=comm(A);
    for(int j=0;j<n;j++)for(int r=0;r<N;r++){double w=D();cur.clear();auto&Q=o[j*N+r];
      if(!kind){for(auto&p:A)for(auto&q:Q)expect(mul(p,q),w);}
      else{for(auto&p:A)for(auto&q:com[j*N+r])expect(mul(p,q),w);for(auto&p:CA)for(auto&q:Q)expect(mul(p,q),-w);}
      for(auto&e:cur)total[e.first]+=e.second;}}
   fprintf(stderr,"block %d kind %d n %d strings %ld\n",B,kind,n,nstr-before);}
 int ne=I();for(int e=0;e<ne;e++){double w=D();Op A=rd();cur.clear();for(auto&s:comm(A))expect(s,w);for(auto&x:cur)total[x.first]+=x.second;}
 // energy per site
 double J1=D(),J2=D(); for(int d=0;d<4;d++){int dx[4]={1,0,1,1},dy[4]={0,1,1,L-1};int q[2]={0,dx[d]*L+dy[d]};total[canon(q,1)]-=0.75L*(d<2?J1:J2);}
 u four=4;for(int i=0;i<4;i++)four*=(u)(N*N); 
 ld r0=0,p3=0,p4=0,big=0;long n4=0;for(auto&e:total){if(!e.first){r0=-e.second;continue;}ld v=fabsl(e.second);big=max(big,v);if(e.first>=four)p4+=v,n4++;else p3+=v;}
 printf("moments %zu (four-pair %ld) value %.12Lf residual<=3 %.6Le residual4 %.6Le largest %.2Le  imaginary dropped %.3Le\nindependent floor %.12Lf\n",total.size()-1,n4,r0,p3,p4,big,imag_total,r0-p3-28*p4);
 if(c>2){FILE*g=fopen(a[2],"wb");for(auto&e:total){double v=e.second;fwrite(&e.first,8,1,g);fwrite(&v,8,1,g);}fclose(g);}}
