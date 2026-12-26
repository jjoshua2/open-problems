#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <cassert>
#include <array>
#include <string>
using std::vector;using std::cout;using big=mpz_class;
int L,N,low,p,q,r,s,a,b,hr=-1,hc=-1;
vector<vector<big>> ww[3];
big power(int a,int n){big x=1;for(int j=0;j<n;j++)x*=a;return x;}
int eq(int x,int i,int y,int j){return ((x>>i)&1)==((y>>j)&1);}
int pop(int x){return __builtin_popcount((unsigned)x);}
bool hole(int i,int j){return i==hr&&j==hc;}
struct RW{big w;int sig;};
RW row(int i,int m){
 int t[3]={0,0,0},e[3]={0,0,0};
 for(int j=0;j<L;j++)for(int k:{0,2}){
 int jj=j+(k==0?1:2);if(jj>=L||hole(i,j)||hole(i,jj))continue;
 t[k]++;e[k]+=eq(m,j,m,jj);}
 return {ww[0][t[0]][e[0]]*ww[2][t[2]][e[2]],2*e[0]-t[0]};
}
RW near(int i,int x,int y){
 int t[3]={0,0,0},e[3]={0,0,0};
 for(int j=0;j<L;j++)for(int d=-1;d<=1;d++){int jj=j+d,k=(d==0?0:1);
 if(jj<0||jj>=L||hole(i-1,j)||hole(i,jj))continue;
 t[k]++;e[k]+=eq(x,j,y,jj);}
 return {ww[0][t[0]][e[0]]*ww[1][t[1]][e[1]],2*e[0]-t[0]};
}
void butterfly(vector<big>&v,int i){
 for(int k=0;k<L;k++){
 unsigned long w0=(hole(i-2,k)||hole(i,k))?1UL:(unsigned long)a*a,w1=(hole(i-2,k)||hole(i,k))?1UL:(unsigned long)b*b;
 int z=1<<k;for(int j=0;j<N;j+=2*z)for(int c=0;c<z;c++){big x=v[j+c],y=v[j+c+z];v[j+c]=w0*x+w1*y;v[j+c+z]=w1*x+w0*y;}}
}
std::pair<big,big> part(bool obs){
 vector<RW> W(N),U(N),A(N*N);
 vector<big>v(N*N),w(N*N),g(obs?N*N:0),k(obs?N*N:0),tmp(N),tg(obs?N:0);
 for(int x=0;x<N;x++){W[x]=row(0,x);U[x]=row(1,x);}
 for(int t=0;t<N;t++)for(int s0=0;s0<N;s0++){
 auto z=near(1,s0,t);v[t*N+s0]=W[s0].w*z.w*U[t].w;
 if(obs)g[t*N+s0]=v[t*N+s0]*(W[s0].sig+z.sig+U[t].sig);}
 for(int i=2;i<L;i++){
 for(int x=0;x<N;x++)W[x]=row(i,x);
 for(int t=0;t<N;t++)for(int u=0;u<N;u++)A[t*N+u]=near(i,t,u);
 for(int t=0;t<N;t++){
 for(int j=0;j<N;j++){tmp[j]=v[t*N+j];if(obs)tg[j]=g[t*N+j];}
 butterfly(tmp,i);if(obs)butterfly(tg,i);
 for(int u=0;u<N;u++){auto& z=A[t*N+u];big f=z.w*W[u].w;w[u*N+t]=tmp[u]*f;
 if(obs)k[u*N+t]=tg[u]*f+w[u*N+t]*(z.sig+W[u].sig);}
 }v.swap(w);if(obs)g.swap(k);
 }
 big Z=0,G=0;for(auto& x:v)Z+=x;for(auto& x:g)G+=x;return {Z,G};
}
int main(int argc,char**argv){
 assert(argc==8);L=std::stoi(argv[1]);p=std::stoi(argv[2]);q=std::stoi(argv[3]);r=std::stoi(argv[4]);s=std::stoi(argv[5]);a=std::stoi(argv[6]);b=std::stoi(argv[7]);N=1<<L;assert(L>=2&&L<=9&&p>=q&&r>=s&&a>=b&&q>0&&s>0&&b>0);
 for(int k=0;k<3;k++){int x=k==0?p:k==1?r:a,y=k==0?q:k==1?s:b;for(int t=0;t<=3*L;t++){ww[k].emplace_back();for(int e=0;e<=t;e++)ww[k][t].push_back(power(x,2*e)*power(y,2*(t-e)));}}
 cout<<"OPEN "<<L<<" "<<p<<" "<<q<<" "<<r<<" "<<s<<" "<<a<<" "<<b<<"\n";
 auto z=part(true);cout<<"Z "<<z.first<<"\nNN "<<z.second<<"\n";
 big X=0;bool done[10][10]={};
 for(int i=0;i<L;i++)for(int j=0;j<L;j++){
 int u=std::min(i,L-1-i),v=std::min(j,L-1-j);if(u>v)std::swap(u,v);if(done[u][v])continue;done[u][v]=true;
 int mult=0;for(int x=0;x<L;x++)for(int y=0;y<L;y++){int k=std::min(x,L-1-x),l=std::min(y,L-1-y);if(k>l)std::swap(k,l);mult+=(k==u&&l==v);}
 hr=u;hc=v;int cn=0,cd=0,ca=0;
 for(int x=0;x<L;x++)for(int y=0;y<L;y++){int dx=abs(x-u),dy=abs(y-v);cn+=(dx+dy==1);cd+=(dx==1&&dy==1);ca+=(dx+dy==2&&(dx==0||dy==0));}
 big holeZ=part(false).first;big numerator=holeZ*power(p*q,cn)*power(r*s,cd)*power(a*b,ca);X+=mult*numerator;
 cout<<"HOLE "<<u<<" "<<v<<" "<<mult<<" "<<cn<<" "<<cd<<" "<<ca<<" "<<holeZ<<"\n";
 }
 cout<<"X "<<X<<"\n";
}
