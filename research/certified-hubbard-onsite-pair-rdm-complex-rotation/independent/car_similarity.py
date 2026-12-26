# literal fixed-sector similarity and pair mode row degrees, independent complex phase control
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict
from sympy import I
def op(s,i,create):
 if bool(s>>i&1)==create:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def apply(s,seq):
 a=1
 for i,c in seq:
  z=op(s,i,c)
  if z is None:return None
  s,k=z;a*=k
 return s,a
# 3-site chain in fixed (1 up,2 down), spin-major.
n=3;st=[s for s in range(1<<(2*n))if (s&7).bit_count()==1 and (s>>n).bit_count()==2];G=[F(1),F(2),F(3)]
def diag(s):return G[0]**((s&1)+((s>>n)&1))*G[1]**(((s>>1)&1)+((s>>(n+1))&1))*G[2]**(((s>>2)&1)+((s>>(n+2))&1))
H=defaultdict(F);Htilde=defaultdict(F);W=defaultdict(F)
for s in st:
 D=((s&7)&(s>>n)).bit_count();H[s,s]-=8*D;Htilde[s,s]-=8*D
 for j,k in [(0,1),(1,2)]:
  for a,b in [(j,k),(k,j)]:
   for off in (0,n):
    z=apply(s,[(b+off,False),(a+off,True)])
    if z:
     t,sg=z;H[t,s]-=sg;Htilde[t,s]-=sg*G[a]/G[b]
     W[t,s]-=sg*((G[a]/G[b]+G[b]/G[a])/2-1)
for t,s in product(st,repeat=2):
 assert Htilde[t,s]==diag(t)/diag(s)*H[t,s]
 assert (Htilde[t,s]+Htilde[s,t])/2==H[t,s]+W[t,s]
 z=apply(s,[(1,False),(1+n,False),(0+n,True),(0,True)])
 if z and z[0]==t:assert diag(t)/diag(s)==(G[0]/G[1])**2
print('literal nonunitary fixed sector similarity, Hermitian W and pair phase PASS')
# 4-site pair row degree all fixed species including asymmetric, actual complex phases q.
n=4;ph=[1,I,-1,-I]
for p,q in product(range(1,4),repeat=2):
 for s in range(256):
  if (s&15).bit_count()!=p or (s>>4).bit_count()!=q:continue
  d=((s&15)&(s>>4)).bit_count();row=defaultdict(int)
  for i,j in product(range(4),repeat=2):
   z=apply(s,[(j,False),(j+4,False),(i+4,True),(i,True)])
   if z:row[z[0]]+=z[1]*ph[i]*ph[j].conjugate() if hasattr(ph[j],'conjugate') else z[1]*ph[i]*ph[j]
  assert row[s]==d
  assert sum(abs(x)for x in row.values())==d*(4-p-q+d+1)
  assert all(((t&15)&(t>>4)).bit_count()==d for t in row)
print('literal complex pair coefficient CAR degree all9 fixed species sectors PASS')
