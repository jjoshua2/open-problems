// spin flip, translation reduction for (5,1),(-1,5) periodic torus. +x=1, +y=-5.
#include <bits/stdc++.h>
using namespace std;
int main(){
 const int n=26,mask=(1<<n)-1;
 vector<int> code(1<<n,-1),rep,size,allowed;
 for(int a=0;a<=mask;a++)if(__builtin_popcount(a)==13&&code[a]<0){
   int b=a,k=rep.size(),cnt=0,ok=15;
   for(int t=0;t<n;t++){
     for(int f=0;f<=1;f++){
        int u=b^(f?mask:0);
        if(code[u]<0)cnt++;
        code[u]=(k<<6)|(2*t+f);
        if(u==a)for(int s=0;s<4;s++)
           if((t*(s>>1)+f*(s&1))&1)ok &= ~(1<<s);
     }
     b=((b<<1)&mask)|(b>>25);
   }
   rep.push_back(a);size.push_back(cnt);allowed.push_back(ok);
 }
 assert(accumulate(size.begin(),size.end(),0)==10400600);
 for(int i=0;i<(int)rep.size();i++){
    int a=rep[i];int row[108]={a,size[i],allowed[i],2*__builtin_popcount(a&0x1555555)-13};
    int off=4;
    for(int l:{1,21,22,6})for(int j=0;j<n;j++){
      int h=(1<<j)+(1<<((j+l)%n));
      row[off++]=__builtin_popcount(a&h)==1?code[a^h]:-1;
    }
    fwrite(row,sizeof(row),1,stdout);
 }
}
