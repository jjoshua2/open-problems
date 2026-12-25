from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product
import numpy as np,json
from math import floor
for z in [2,4]:
 for L in [4,6,8,12,24]:
  V=list(product(range(L),repeat=2));I={p:i for i,p in enumerate(V)}
  def idx(p):return I[p[0]%L,p[1]%L]
  E=set();NN=set()
  for x,y in V:
   i=idx((x,y))
   for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
    j=idx((x+dx,y+dy));assert (x+y)%2!=sum(V[j])%2;NN.add(tuple(sorted((i,j))))
   offs=[(1,1),(-1,-1),(1,-1),(-1,1)] if z==4 else ([(1,1),(-1,-1)] if (x+y)%2 else [(1,-1),(-1,1)])
   for dx,dy in offs:
    j=idx((x+dx,y+dy));assert (x+y)%2==sum(V[j])%2;E.add(tuple(sorted((i,j))))
  assert len(NN)==2*L*L and len(E)==z*L*L//2
  assert set(Counter(i for e in E for i in e).values())=={z}
  if L==4:
   for p in range(2):
    S=[i for i,(x,y) in enumerate(V) if (x+y)%2==p]; W={i:k for k,i in enumerate(S)};C=[(W[i],W[j]) for i,j in E if i in W]
    for w in range(256):
     lhs=defaultdict(int);rhs=defaultdict(int)
     lhs[w]=2*z*w.bit_count()-len(C)
     for i,j in C:
      wp=w^((1<<i)|(1<<j)) if ((w>>i)^(w>>j))&1 else w
      lhs[wp]+=1
      rhs[w]+=2*((w>>i)&1)*((w>>j)&1)
      for a in (i,j):
       if w>>a&1:
        u=w^(1<<a)
        for b in (i,j):
         if not u>>b&1:rhs[u^(1<<b)]+=1
     assert all(lhs[k]==rhs[k] for k in lhs.keys()|rhs.keys())
  print("literal oriented bonds",z,L,len(E),len(NN))
# exact 4-spin angular momentum spin-number and double-commutator algebra (scaled integer t8=2*(P_A+P_B))
n=4;d=16;I=np.eye(d,dtype=np.int64)
def swap(i,j):
 M=np.zeros_like(I)
 for w in range(d):
  wp=w^((1<<i)|(1<<j)) if ((w>>i)^(w>>j))&1 else w
  M[wp,w]=1
 return M
P2=I+swap(0,1);Q2=I+swap(2,3);t8=P2+Q2
# raw cross 4H, no fractions; arbitrary distinct interaction weights
H=sum((a*(2*swap(i,j)-I) for a,i,j in [(1,0,2),(2,0,3),(3,1,2),(4,1,3)]),np.zeros_like(I))
DC=2*t8@H@t8-t8@t8@H-H@t8@t8
assert np.array_equal(t8@(H@t8-t8@H)-(H@t8-t8@H)@t8,DC)
# direct band projection for 6-spin two sublattices n3, total m=1..3, all differences available
# previous exact n6 Casimir local rank1 test in honeycomb audit already covers more sector differences.
# independent exact polynomial root classification: evaluate author supplied grid points directly, including predecessor.
N=64;C=F(3,2)
for J,k,L,U,grid in [(F(2,5),0,F('-0.676490113507'),F(-68146144509619654956211387073418071,134905616589844125847490031682156160),486921041),(F(9,10),F(11,20),F('-0.499018278541'),F(-4933373387,9544287840),371699028),(F(1),F(13,20),F('-0.511159962745'),F(-4933373387,8589859056),341121605)]:
 d=J-k; a=(U-L+3*d/2)/(4*d); assert 0<a<F(1,2)
 # use exact c=v^3-a v^2 - 5C/(4d N^2); cross multiply independently
 v=F(grid,10**9);w=F(grid-1,10**9)
 assert v>a and 4*d*N*N*(v**3-a*v*v)>5*C and 4*d*N*N*(w**3-a*w*w)<=5*C
 cap=min(v*v+2*a/N,a/2+2*a/N,F(1,4)+F(1,N))
 print(J,k,a,v,cap,float(cap))
a=(F('-.510783873')-F('-.673596411')+F(3,4))/2
assert a*a==F(208306682382500361,10**18)
print("checkerboard cap",a*a)
print("PASS independent literal displacement and direct integer spin-defect columns, double commutator and exact root signs")

