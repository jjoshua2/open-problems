#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <string>
#include <cassert>
#include <array>
using std::vector;using std::cout;using big=mpz_class;
int L,C,N,low,p,q,r,s,a,b;
vector<vector<big>> wn,wd,wa;
big powi(int a,int n){big x=1;for(int i=0;i<n;i++)x*=a;return x;}
vector<vector<big>> tab(int p,int q,int M){vector<vector<big>> out(M+1);for(int m=0;m<=M;m++){out[m].resize(m+1);for(int k=0;k<=m;k++)out[m][k]=powi(p,2*k)*powi(q,2*(m-k));}return out;}
int eq(int x,int i,int y,int j){return ((x>>i)&1)==((y>>j)&1);}
int pop(int x){return __builtin_popcount((unsigned)x);}
big rowweight(int i,int mask,bool wire,bool hole){
 int nn=L-1,en=nn-pop((mask^(mask>>1))&low);int na=L-2,ea=na-pop((mask^(mask>>2))&((1<<(L-2))-1));
 if(hole){assert(i==C);nn-=2;en-=eq(mask,C,mask,C-1)+eq(mask,C,mask,C+1);na-=2;ea-=eq(mask,C,mask,C-2)+eq(mask,C,mask,C+2);}
 int nd=0,ed=0;
 if(wire)for(int j=0;j<L;j++){
  for(auto v: {std::array<int,2>{-1,0},{1,0},{0,-1},{0,1}}){int x=i+v[0],y=j+v[1];if(x<0||x>=L||y<0||y>=L){nn++;en+=((mask>>j)&1)==0;}}
  for(auto v: {std::array<int,2>{-1,-1},{-1,1},{1,-1},{1,1}}){int x=i+v[0],y=j+v[1];if(x<0||x>=L||y<0||y>=L){nd++;ed+=((mask>>j)&1)==0;}}
  for(auto v: {std::array<int,2>{-2,0},{2,0},{0,-2},{0,2}}){int x=i+v[0],y=j+v[1];if(x<0||x>=L||y<0||y>=L){na++;ea+=((mask>>j)&1)==0;}}
 }
 return wn[nn][en]*wd[nd][ed]*wa[na][ea];
}
// phase=0 no deletion; +1 center in new row; -1 center in prior row.
big nearweight(int x,int y,int phase,const vector<vector<big>>&K){
 int en=L-pop(x^y),ed=2*(L-1)-pop((x^(y>>1))&low)-pop(((x>>1)^y)&low);
 if(phase){en-=eq(x,C,y,C);if(phase==1)ed-=eq(x,C-1,y,C)+eq(x,C+1,y,C);
 else ed-=eq(x,C,y,C-1)+eq(x,C,y,C+1);}
 return K[en][ed];
}
vector<vector<big>> makeK(int phase){
 int nt=L-(phase?1:0),dt=2*(L-1)-(phase?2:0);vector<vector<big>> K(nt+1,vector<big>(dt+1));
 for(int i=0;i<=nt;i++)for(int j=0;j<=dt;j++)K[i][j]=wn[nt][i]*wd[dt][j];return K;
}
void butterfly(vector<big>& v,bool del){
 for(int k=0;k<L;k++){
  const int stride=1<<k;unsigned long w0=(del&&k==C)?1UL:(unsigned long)a*a,w1=(del&&k==C)?1UL:(unsigned long)b*b;
  for(int m=0;m<N;m+=2*stride)for(int i=0;i<stride;i++){
   big x=v[m+i],y=v[m+i+stride];v[m+i]=w0*x+w1*y;v[m+i+stride]=w1*x+w0*y;
  }
 }
}
big part(bool wire,bool hole,bool obs){
 assert(!hole||wire);assert(!obs||!wire);
 auto K=makeK(0),Kh=makeK(1);
 vector<big> W0(N),W1(N),v(N*N),u(N*N),tmp(N);
 for(int x=0;x<N;x++){W0[x]=rowweight(0,x,wire,false);W1[x]=rowweight(1,x,wire,false);}
 for(int t=0;t<N;t++)for(int s0=0;s0<N;s0++)v[t*N+s0]=W0[s0]*nearweight(s0,t,0,K)*W1[t];
 for(int i=2;i<L;i++){
  int phase=hole?(i==C?1:i==C+1?-1:0):0;bool del=hole&&(i==C||i==C+2);
  vector<big> W(N);for(int t=0;t<N;t++){
   W[t]=rowweight(i,t,wire,hole&&i==C);
   if(obs&&i==C&&!eq(t,C,t,C+1))W[t]=-W[t];
  }
  for(int t=0;t<N;t++){
   for(int j=0;j<N;j++)tmp[j]=v[t*N+j];
   butterfly(tmp,del);
   for(int s0=0;s0<N;s0++)u[s0*N+t]=tmp[s0]*nearweight(t,s0,phase,phase?Kh:K)*W[s0];
  }
  v.swap(u);
 }
 big Z=0;for(auto& v0:v)Z+=v0;return Z;
}
int main(int argc,char**argv){
 assert(argc==8);L=std::stoi(argv[1]);p=std::stoi(argv[2]);q=std::stoi(argv[3]);r=std::stoi(argv[4]);s=std::stoi(argv[5]);a=std::stoi(argv[6]);b=std::stoi(argv[7]);
 assert(L>=5&&L%2==1&&L<=9&&p>=q&&q>0&&r>=s&&s>0&&a>=b&&b>0);C=L/2;N=1<<L;low=(1<<(L-1))-1;wn=tab(p,q,6*L+8);wd=tab(r,s,6*L+8);wa=tab(a,b,6*L+8);
 cout<<"CASE "<<L<<" "<<p<<" "<<q<<" "<<r<<" "<<s<<" "<<a<<" "<<b<<"\n";
 big Zf=part(false,false,false),Zzz=part(false,false,true),Zw=part(true,false,false),Zh=part(true,true,false);
 cout<<"Zf "<<Zf<<"\nZzz "<<Zzz<<"\nZw "<<Zw<<"\nZh "<<Zh<<"\nXnum "<<Zh*powi(p*q,4)*powi(r*s,4)*powi(a*b,4)<<"\n";
}
