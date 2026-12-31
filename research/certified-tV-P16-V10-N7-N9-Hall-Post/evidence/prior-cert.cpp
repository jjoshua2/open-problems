#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using Z=mpz_class;
int main(int argc,char**argv){
 assert(argc==4);ifstream in(argv[1]);int n;in>>n;assert(n>0&&n<=504);
 vector<vector<long>> A(n,vector<long>(n));vector<vector<Z>> B(n,vector<Z>(n)),BA(n,vector<Z>(n));long mxA=0;Z mxB=0;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){in>>A[i][j];mxA=max(mxA,labs(A[i][j]));}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){in>>B[i][j];assert(j<=i||B[i][j]==0);assert(i!=j||B[i][j]==(Z(1)<<40));Z v=abs(B[i][j]);if(v>mxB)mxB=v;}
 assert(in.good()||in.eof());assert(mxA>0&&mxB>0);
 Z baBound=Z(n)*mxA*mxB,cBound=Z(n)*baBound*mxB;
 assert(mpz_sizeinbase(cBound.get_mpz_t(),2)<=512);
 vector<vector<pair<int,long>>> cols(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++){assert(A[i][j]==A[j][i]);if(A[i][j])cols[j].push_back({i,A[i][j]});}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(auto [k,a]:cols[j])if(k<=i)BA[i][j]+=B[i][k]*a;
 vector<Z> d(n),rad(n);long long total=0;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
  Z x=0;for(int k=0;k<=j;k++)mpz_addmul(x.get_mpz_t(),BA[i][k].get_mpz_t(),B[j][k].get_mpz_t());
  assert(abs(x)<=cBound);if(i==j)d[i]=x;else{rad[i]+=abs(x);rad[j]+=abs(x);}total++;
 }
 int neg=0,pass=1;ofstream out(argv[2]);Z marginMin;
 for(int i=0;i<n;i++){Z margin=abs(d[i])-rad[i];pass&=margin>0;neg+=d[i]<0;if(!i||margin<marginMin)marginMin=margin;out<<i<<"\t"<<d[i]<<"\t"<<rad[i]<<"\t"<<margin<<"\n";}
 ofstream rec(argv[3]);rec<<"n "<<n<<" negative "<<neg<<" pass "<<pass<<" min "<<marginMin<<" matrix_bound "<<cBound<<" entries "<<total<<"\n";
 return pass?0:3;
}
