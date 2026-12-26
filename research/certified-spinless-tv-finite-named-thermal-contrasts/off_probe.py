from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from functools import lru_cache
import sys,json,math
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log
def cosfrac(x):
 x=F(x)%1;x=min(x,1-x);return cos(2*PI*x)
@lru_cache(None)
def diagonal(d,T):
 a,b=(32,1)if d==1 else (8,8);N=a*b
 return sum(exp(2*(cosfrac(F(x,a))+(cosfrac(F(y,b))if d==2 else I(0)))/T)for x,y in product(range(a),range(b)))/N
@lru_cache(None)
def count_tile(w):
 counts=Counter()
 for p in range(1<<(w*w)):
  n=p.bit_count();bonds=sum((p>>(i+w*j)&1)*(p>>(i+1+w*j)&1)for i in range(w-1)for j in range(w))+sum((p>>(i+w*j)&1)*(p>>(i+w*(j+1))&1)for i in range(w)for j in range(w-1))
  counts[n,bonds]+=1
 assert sum(counts.values())==2**(w*w)
 return counts
def atomic(d,V,T):
 if d==1:
  N=32;k=16
  a=I(0)
  for r in range(1,k+1):
   z=F(N,r)*math.comb(k-1,r-1)*math.comb(N-k-1,r-1)
   assert z.denominator==1
   a+=z*exp(-F(V,T)*(k-r))
  assert sum(F(N,r)*math.comb(k-1,r-1)**2 for r in range(1,k+1))==math.comb(N,k)
  return a
 N=64;k=32;w=4;m=N//(w*w);weight=F(w,w-1)*V/T
 coeff=[I(0)]*(w*w+1)
 for(n,b),z in count_tile(w).items():coeff[n]+=z*exp(-weight*b)
 D=[I(1)]+[I(0)]*k
 for j in range(m):
  D=[sum(coeff[n]*D[i-n]for n in range(min(w*w,i)+1))for i in range(k+1)]
 assert D[k].l>0
 return D[k]
out=[]
for d,T,V in product([1,2],[1,2,4],[5,6,8,10,12,16,24,32]):
 N=32 if d==1 else 64
 f=(-F(T,N)*(log(atomic(d,V,T))+N//2*log(diagonal(d,T)))).lower()
 r={'d':d,'T':T,'V':V,'floor':str(F(math.floor(f*10**12),10**12))}
 out.append(r)
print(json.dumps(out))
