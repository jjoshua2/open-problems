#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <string>
#include <cassert>
#include <array>
using std::vector;using std::cout;
using big=mpz_class;
int L,C,N,low,p,q,r,s;vector<vector<big>> wn,wd;
big powi(int a,int b){big x=1;for(int i=0;i<b;i++)x*=a;return x;}
vector<vector<big>> tab(int p,int q,int N){vector<vector<big>> out(N+1);for(int m=0;m<=N;m++){out[m].resize(m+1);for(int k=0;k<=m;k++)out[m][k]=powi(p,2*k)*powi(q,2*(m-k));}return out;}
int eqbit(int a,int i,int b,int j){return ((a>>i)&1)==((b>>j)&1);}
int pop(int a){return __builtin_popcount((unsigned)a);}
big rowweight(int i,int mask,bool wire,bool hole){
 int n=L-1,a=n-pop((mask^(mask>>1))&low);
 if(hole){assert(i==C);n-=2;a-=eqbit(mask,C,mask,C-1)+eqbit(mask,C,mask,C+1);}
 int nd=0,ad=0;
 if(wire)for(int j=0;j<L;j++){
  for(auto v: {std::array<int,2>{-1,0},{1,0},{0,-1},{0,1}}){int x=i+v[0],y=j+v[1];if(x<0||x>=L||y<0||y>=L){n++;a+=((mask>>j)&1)==0;}}
  for(auto v: {std::array<int,2>{-1,-1},{-1,1},{1,-1},{1,1}}){int x=i+v[0],y=j+v[1];if(x<0||x>=L||y<0||y>=L){nd++;ad+=((mask>>j)&1)==0;}}
 }
 return wn[n][a]*wd[nd][ad];
}
vector<big> matvec(const vector<big>& v,bool hole){
 vector<big> ans(N);int nt=L-(hole?1:0),dt=2*(L-1)-(hole?2:0);
 vector<vector<big>> K(nt+1,vector<big>(dt+1));for(int a=0;a<=nt;a++)for(int b=0;b<=dt;b++)K[a][b]=wn[nt][a]*wd[dt][b];
 for(int t=0;t<N;t++){
  big acc=0;
  for(int b=0;b<N;b++){
   int a=L-pop(b^t),c=2*(L-1)-pop((b^(t>>1))&low)-pop(((b>>1)^t)&low);
   if(hole){a-=eqbit(b,C,t,C);c-=eqbit(b,C-1,t,C)+eqbit(b,C+1,t,C);}
   assert(a>=0&&a<=nt&&c>=0&&c<=dt);acc+=v[b]*K[a][c];
  }
  ans[t]=acc;
 }
 return ans;
}
vector<big> half(bool wire){
 vector<big> v(N);for(int x=0;x<N;x++)v[x]=rowweight(0,x,wire,false);
 for(int i=1;i<C;i++){
  v=matvec(v,false);for(int x=0;x<N;x++)v[x]*=rowweight(i,x,wire,false);
 }
 return v;
}
int main(int argc,char**argv){
 assert(argc==6);L=std::stoi(argv[1]);p=std::stoi(argv[2]);q=std::stoi(argv[3]);r=std::stoi(argv[4]);s=std::stoi(argv[5]);assert(L>=3&&L%2==1&&L<=13&&p>=q&&q>0&&r>=s&&s>0);C=L/2;N=1<<L;low=(1<<(L-1))-1;wn=tab(p,q,4*L+4);wd=tab(r,s,4*L+4);
 auto f=matvec(half(false),false);big Zf=0,Zzz=0;
 for(int t=0;t<N;t++){big w=rowweight(C,t,false,false)*f[t]*f[t];Zf+=w;if(eqbit(t,C,t,C+1))Zzz+=w;else Zzz-=w;}
 auto a=half(true);auto b=matvec(a,false),c=matvec(a,true);big Zw=0,Zh=0;
 for(int t=0;t<N;t++){Zw+=rowweight(C,t,true,false)*b[t]*b[t];Zh+=rowweight(C,t,true,true)*c[t]*c[t];}
 cout<<"CASE "<<L<<" "<<p<<" "<<q<<" "<<r<<" "<<s<<"\n";
 cout<<"Zf "<<Zf<<"\nZzz "<<Zzz<<"\nZw "<<Zw<<"\nZh "<<Zh<<"\nXnum "<<Zh*powi(p*q,4)*powi(r*s,4)<<"\n";
}
