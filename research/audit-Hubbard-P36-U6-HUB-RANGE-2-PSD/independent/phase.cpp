#include <cstdint>
#include <cmath>
#include <vector>
extern "C" int phase(const int64_t* Z, int n,int a,int b,double* R,double* I){
 const int cr[6]={2,1,-1,-2,-1,1},ci[6]={0,1,1,0,-1,-1};
 std::vector<__int128> rr(n*n),ii(n*n);
 for(int i=0;i<n*n;i++){
   __int128 re=0,im=0;
   for(int x=0;x<6;x++)for(int y=0;y<6;y++){
     int ph=(a*x+b*y)%6; __int128 z=Z[36*i+6*x+y];
     re+=z*cr[ph]; im+=z*ci[ph];
   }
   rr[i]=re;ii[i]=im;
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int k=i*n+j,l=j*n+i;
   if(rr[k]!=rr[l] || ii[k]!=-ii[l])return 1;
   R[k]=(double)rr[k];I[k]=(double)ii[k];
 }
 return 0;
}
