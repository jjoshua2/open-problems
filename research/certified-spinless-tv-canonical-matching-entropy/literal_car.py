import sympy as S
from fractions import Fraction as F
from itertools import combinations
def C(n,i):
 A=S.zeros(1<<n)
 for b in range(1<<n):
  if b>>i&1:A[b^(1<<i),b]=(-1)**((b&((1<<i)-1)).bit_count())
 return A
def conv(a,b):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
def verify(n,edges,matchings,r,w):
 I=S.eye(1<<n);c=[C(n,i) for i in range(n)]
 Q=[a.T*a for a in c];K={};Z={}
 for i,j in edges:
  L=c[i].T*c[j]+c[j].T*c[i]
  D=Q[i]*Q[j]
  assert L**3==L and L*D==D*L==S.zeros(1<<n)
  R=I+S.Rational((r+1/r)/2-1)*L**2+S.Rational((r-1/r)/2)*L+S.Rational(w-1)*D
  assert R.T==R
  K[(i,j)]=L;Z[(i,j)]=R
 seen={e:F(0) for e in edges}
 for matching,alpha in matchings:
  assert len(set(v for e in matching for v in e))==2*len(matching)
  A=I
  for e in matching:
   seen[e]+=alpha
   for f in matching:assert Z[e]*Z[f]==Z[f]*Z[e]
   A=A*Z[e]
  poly=[F(1)]
  for _ in matching:poly=conv(poly,[F(1),r+1/r,w])
  for _ in range(n-2*len(matching)):poly=conv(poly,[F(1),F(1)])
  for k in range(n+1):
   trace=sum(A[b,b] for b in range(1<<n) if b.bit_count()==k)
   assert trace==poly[k]
 assert sum(a for m,a in matchings)==1 and len(set(seen.values()))==1
 return sorted(set(seen.values()))
# open chain 5 with unmatched monomers; cycle6 including fermionic seam; triangle non-bipartite.
E=[(i,i+1) for i in range(4)]
assert verify(5,E,[(E[::2],F(1,2)),(E[1::2],F(1,2))],F(3,2),F(1,4))==[F(1,2)]
E=[(i,i+1) for i in range(5)]+[(0,5)]
assert verify(6,E,[(E[::2],F(1,2)),(E[1::2],F(1,2))],F(7,4),F(3,2))==[F(1,2)]
E=[(0,1),(1,2),(0,2)]
assert verify(3,E,[([e],F(1,3)) for e in E],F(2),F(1,8))==[F(1,3)]
print('literal CAR canonical trace all particle counts PASS: 5O chain with monomers, 6P cycle seam, triangle fractional matching')
# Census 8x8 four perfect matchings
n=8;match=[]
for axis in (0,1):
 for p in (0,1):
  m=[]
  for i in range(n):
   for j in range(n):
    if (i,j)[axis]%2!=p:continue
    a=i*n+j;b=((i+1)%n)*n+j if axis==0 else i*n+(j+1)%n
    m.append(tuple(sorted((a,b))))
  assert len(m)==32 and sorted(v for e in m for v in e)==list(range(64));match+=m
assert len(set(match))==len(match)==128
print('8x8 exact covering all 128 edges and each matching covers each site exactly once')
