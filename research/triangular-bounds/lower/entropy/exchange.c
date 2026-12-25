#include <string.h>
#include <stdlib.h>
/* swaps of neighbouring spins in the path basis on the rows of V (n x d, row-major), columns in chunks, threads over chunks */
#define GEN(NAME,T) \
void NAME(T*V,long n,long d,int nsw,const int**I,const int**K,const T**C,const T**O,const long*len,const int**F,const long*flen){ \
  const long ch=32; \
  _Pragma("omp parallel for schedule(dynamic,1)") \
  for(long a=0;a<d;a+=ch){ long m=a+ch<d?ch:d-a; T*x=(T*)aligned_alloc(64,((n*ch*sizeof(T)+63)/64)*64); \
    for(long i=0;i<n;i++){ memcpy(x+i*ch,V+i*d+a,m*sizeof(T)); if(m<ch) memset(x+i*ch+m,0,(ch-m)*sizeof(T)); } \
    for(int s=0;s<nsw;s++){ const int*ii=I[s],*kk=K[s]; const T*c=C[s],*o=O[s]; \
      for(long p=0;p<len[s];p++){ T*restrict y=x+(long)ii[p]*ch; T*restrict z=x+(long)kk[p]*ch; const T cc=c[p],oo=o[p]; \
        for(int j=0;j<ch;j++){ T u=y[j],v=z[j]; y[j]=oo*v-cc*u; z[j]=oo*u+cc*v; } } \
      for(long p=0;p<flen[s];p++){ T*restrict y=x+(long)F[s][p]*ch; for(int j=0;j<ch;j++) y[j]=-y[j]; } } \
    for(long i=0;i<n;i++) memcpy(V+i*d+a,x+i*ch,m*sizeof(T)); free(x); } }
GEN(swaps32,float)
GEN(swaps64,double)
