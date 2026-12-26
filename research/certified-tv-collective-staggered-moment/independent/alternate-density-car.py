
import numpy as np
from fractions import Fraction as F
from itertools import product
import json,math
# Independently transpose transfer: dp[first,last,Nf,imbalance] but first-mask rotation symmetry use all64.
P=64
pc=np.array([i.bit_count()for i in range(P)])
z=np.array([sum((-1)**x*((i>>x)&1)for x in range(6))for i in range(P)])
horizontal=np.array([sum(((i>>x)&1)*((i>>((x+1)%6))&1)for x in range(6))for i in range(P)])
overlap=np.array([[(i&j).bit_count()for j in range(P)]for i in range(P)],dtype=np.int16)
assert horizontal[63]==6
out={}
for a in range(P):
 d=np.full((P,14,27),-1000,dtype=np.int16);d[a,pc[a],13+z[a]]=horizontal[a]
 for row in range(1,6):
  t=np.full_like(d,-1000)
  for s in range(P):
   best=np.max(d+overlap[:,s,None,None],axis=0)+horizontal[s]
   n=pc[s];r=(-1)**row*z[s]
   if r>=0:t[s,n:,r:]=best[:14-n,:27-r]
   else:t[s,n:,:27+r]=best[:14-n,-r:]
  d=t
 res=np.max(d[:,13,:]+overlap[:,a,None],axis=0)
 for k,v in enumerate(res):
  if v>=0:out[k-13]=max(out.get(k-13,-1),int(v))
assert sorted(out.items())==[(i,[19,17,16,12,8,4,0][(abs(i)-1)//2])for i in range(-13,14,2)]
print('Density independent vectorized row DP PASS', sorted(out.items()))
# all charge words literal CAR for 3 opposite-energy pairs, fixed number 0..3, and inter-block sign
def hop(mask,i,j):
 if not mask>>j&1 or mask>>i&1:return None
 s=(-1)**((mask&((1<<j)-1)).bit_count())
 m=mask^(1<<j);s*=(-1)**((m&((1<<i)-1)).bit_count())
 return m^(1<<i),s
def I(mask):
 v={}
 for i in range(3):
  for a,b in [(2*i,2*i+1),(2*i+1,2*i)]:
   r=hop(mask,a,b)
   if r:
    m,s=r;v[m]=v.get(m,0)+s
 return v
ws=[F(2,5),F(1),F(3,4)];sig=[2,0,1]
def wt(m):return math.prod(ws[i]if ((m>>(2*i))&3)==2 else F(1)for i in range(3))
def kval(m):return sum(s*(((m>>(2*i+1))&1)-((m>>(2*i))&1))for i,s in enumerate(sig))
for m in range(64):
 singles=[i for i in range(3)if ((m>>(2*i))&3) in (1,2)]
 ii={}
 for k,v in I(m).items():
  for u,w in I(k).items():ii[u]=ii.get(u,0)+v*w
 target={m:len(singles)} if singles else {}
 for a,b in __import__('itertools').combinations(singles,2):target[m^(3<<(2*a))^(3<<(2*b))]=2
 assert ii==target
 r=[ws[i]if ((m>>(2*i))&3)==1 else 1/ws[i]for i in singles]
 Y=len(r)+2*sum(x*y for x,y in __import__('itertools').combinations(r,2))
 assert Y==sum(c*wt(k)/wt(m)for k,c in ii.items())
 if m.bit_count()<=3:
  double=[i for i in range(3)if (m>>(2*i))&3==3];empty=[i for i in range(3)if (m>>(2*i))&3==0]
  for a,b in product(double,empty):
   v=(m^(2<<(2*a)))|(1<<(2*b));assert v.bit_count()==m.bit_count()
   assert kval(v)<=kval(m)
   assert sum(c*wt(k)/wt(v)for k,c in {(j):sum(c*d for i,c in I(v).items()for jj,d in I(i).items()if jj==j)for i in I(v)for j in I(i)}.items())>Y
print('Literal independent 64 Fock I²/positive ratios/double+empty dominance PASS')
