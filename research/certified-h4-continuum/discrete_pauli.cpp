#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
using I=int64_t;
int main(){
 int n; if(!(std::cin>>n))return 1;std::vector<I> Q(n),W((size_t)n*n);for(auto &v:Q)std::cin>>v;for(auto &v:W)std::cin>>v;
 std::vector<int> inside(n);for(auto &v:inside)std::cin>>v;I gap;std::cin>>gap;
 auto w=[&](int i,int j){return W[(size_t)i*n+j];};
 auto pen=[&](int i,int j,int k,int l){return gap*std::max(0,inside[i]+inside[j]+inside[k]+inside[l]-2);};
 I best=-4*Q[0]+6*w(0,0)+pen(0,0,0,0);int aa=0,bb=0,cc=0,dd=0;uint64_t tested=0;
 for(int i=0;i<n;i++){
  if(-4*Q[i]>=best)break;
  I e=-Q[i];
  for(int j=i;j<n;j++){
   I ej=e-Q[j]+w(i,j);if(ej-2*Q[j]>=best)continue;
   I mn=INT64_MAX;for(int l=j;l<n;l++)mn=std::min(mn,-Q[l]+w(i,l)+w(j,l));if(ej+2*mn>=best)continue;
   for(int k=j;k<n;k++){
    I ek=ej-Q[k]+w(i,k)+w(j,k);
    if(ek-Q[k]>=best)continue;
    for(int l=k;l<n;l++){
     if(ek-Q[l]>=best)break;
     I v=ek-Q[l]+w(i,l)+w(j,l)+w(k,l)+pen(i,j,k,l);++tested;
     if(v<best){best=v;aa=i;bb=j;cc=k;dd=l;}
    }
   }
  }
 }
 std::cout<<best<<" "<<aa<<" "<<bb<<" "<<cc<<" "<<dd<<" "<<tested<<"\n";
}
