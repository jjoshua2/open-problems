#include <bits/stdc++.h>
using namespace std;using I=int64_t;constexpr int N=256,L=504;constexpr I INF=1LL<<62;
using Mat=vector<I>;
I plusok(I a,I b){assert(a<INF&&b<INF);__int128 s=(__int128)a+b;assert(s>-INF&&s<INF);return I(s);}
Mat mult(Mat const&a,Mat const&b){Mat c(N*N,INF);for(int i=0;i<N;i++)for(int k=0;k<N;k++){I x=a[i*N+k];if(x==INF)continue;for(int j=0;j<N;j++){I y=b[k*N+j];if(y==INF)continue;I t=plusok(x,y);if(t<c[i*N+j])c[i*N+j]=t;}}return c;}
int next(int s,int d){return (s%64)*4+d;}
int main(){
 array<array<I,1024>,4> c{};ifstream f("costs.tsv");int i;I a,b,cc,dd;int nr=0;while(f>>i>>a>>b>>cc>>dd){assert(i==nr++);c[0][i]=a;c[1][i]=b;c[2][i]=cc;c[3][i]=dd;}assert(nr==1024);
 ofstream o("global.tsv");auto st=chrono::steady_clock::now();
 for(int z=0;z<4;z++){
  Mat base(N*N,INF),acc(N*N,INF);for(int i=0;i<N;i++){acc[i*N+i]=0;for(int d=0;d<4;d++)base[i*N+next(i,d)]=c[z][i*4+d];}
  int n=L;while(n){if(n&1)acc=mult(acc,base);n>>=1;if(n)base=mult(base,base);}
  ofstream all("all-starts.tsv",ios::app);for(int i=0;i<N;i++)all<<z<<'\t'<<i<<'\t'<<acc[i*N+i]<<'\n'; all.close(); I best=INF;int p=-1;for(int i=0;i<N;i++)if(acc[i*N+i]<best){best=acc[i*N+i];p=i;}assert(p>=0);
  vector<array<I,N>> dp(L+1);for(auto&v:dp)v.fill(INF);dp[0][p]=0;
  for(int t=1;t<=L;t++)for(int i=0;i<N;i++)for(int d=0;d<4;d++){I v=dp[t-1][next(i,d)];if(v!=INF)dp[t][i]=min(dp[t][i],plusok(c[z][i*4+d],v));}
  assert(dp[L][p]==best);string w;for(int h=3;h>=0;h--)w+='0'+((p>>(2*h))&3);int s=p;
  for(int t=L;t>=1;t--){bool good=false;for(int d=0;d<4;d++){int j=next(s,d);I v=dp[t-1][j];if(v!=INF&&plusok(v,c[z][s*4+d])==dp[t][s]){w+='0'+d;s=j;good=true;break;}}assert(good);}
  assert(s==p&&w.substr(0,4)==w.substr(L,4));w.resize(L);I direct=0;int up=0,dn=0;
  for(int j=0;j<L;j++){int i=0;for(int k=0;k<5;k++)i=4*i+(w[(j+k)%L]-'0');direct=plusok(direct,c[z][i]);up+=(w[j]-'0')&1;dn+=(w[j]-'0')>>1;}
  assert(direct==best);I alt=0;int altup=0,altdn=0;string aw;for(int j=0;j<L;j++)aw+=j%2?'3':'0';for(int j=0;j<L;j++){int a=0;for(int k=0;k<5;k++)a=4*a+aw[(j+k)%L]-'0';alt=plusok(alt,c[z][a]);altup+=(aw[j]-'0')&1;altdn+=(aw[j]-'0')>>1;}assert(altup==252&&altdn==252);ofstream al("literal-alternating.tsv",ios::app);al<<z<<'\t'<<alt<<'\t'<<altup<<'\t'<<altdn<<'\n';o<<z<<'\t'<<best<<'\t'<<up<<'\t'<<dn<<'\t'<<w<<'\n';
  cout<<"exact minplus "<<z<<" "<<best<<" charges "<<up<<" "<<dn<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<endl;
 }
}
