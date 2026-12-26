from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import sys,json,math
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log,D
def cosfrac(x):
 x=F(x)%1;x=min(x,1-x);return cos(2*PI*x)
def determinant(M):
 # exact Bareiss with positive pivots (integer midpoint+radius PSD)
 a=[r[:]for r in M];z=1;n=len(M)
 for j in range(n-1):
  p=a[j][j];assert p>0
  for i in range(j+1,n):
   for k in range(j+1,n):
    q=p*a[i][k]-a[i][j]*a[j][k];assert q%z==0;a[i][k]=q//z
  z=p
 assert a[-1][-1]>0
 return a[-1][-1]
@lru_cache(None)
def coeff(T):
 N=32;k=16;ker=[]
 for r in range(k):
  ker.append(sum(exp(2*cosfrac(F(j,N))/T)*cosfrac(F(j*r,N))for j in range(N))/N)
 dets=[F(0)]
 for l in range(1,k+1):
  a=[[ker[abs(i-j)]for j in range(l)]for i in range(l)]
  M=[[v.l+v.u for v in row]for row in a];R=max(sum(v.u-v.l for v in row)for row in a)
  A=[[M[i][j]+(R if i==j else 0)for j in range(l)]for i in range(l)]
  dets.append(F(determinant(A),(2*D)**l))
 # positive ordered compositions weights.
 A=[F(1)]+[F(0)]*k;out=[]
 for r in range(1,k+1):
  A=[sum(A[j-i]*dets[i]for i in range(1,j+1))for j in range(k+1)]
  z=F(N,r)*math.comb(N-k-1,r-1)*A[k]
  out.append(z)
 return out
out=[]
for T in [1,2,4]:
 a=coeff(T)
 for V in map(F,["5","6","7","8","9","19/2","10","21/2","11","12","16","24","32"]):
  Z=sum(w*exp(-V*(16-(r+1))/T)for r,w in enumerate(a))
  f=(-F(T,32)*log(Z)).lower()
  out.append(dict(d=1,T=T,V=str(V),floor=str(F(math.floor(f*10**12),10**12))))
print(json.dumps(out))
