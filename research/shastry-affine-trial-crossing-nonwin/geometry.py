from itertools import product
from pathlib import Path
from collections import Counter
import json
from fractions import Fraction as F
p=Path('qmbl_shastry_generic_frozen')
w=json.loads((p/'ssF33_integer.json').read_text());g=w['graph']
co=list(map(tuple,g['coords']));assert set(co)==set(product(range(3),repeat=2)) and len(co)==9
S=list(product(range(4),range(1,5)));loc={(4*a+x,4*b+y):(i,j)for i,(a,b)in enumerate(co)for j,(x,y)in enumerate(S)}
assert len(loc)==144
def partner(a):
 x,y=a;return (x+(-1)**y,y+(-1)**x)
def bonds(X):
 X=set(X);out={}
 for a in X:
  x,y=a
  for b in ((x+1,y),(x,y+1)):
   if b in X:out[frozenset((a,b))]=4
  b=partner(a);assert partner(b)==a
  if b in X:out[frozenset((a,b))]=5
 return out
E=bonds(loc);le=bonds(S)
expected={frozenset(((i,S.index(a)),(i,S.index(b)))):v for i in range(9)for e,v in le.items()for a,b in [tuple(e)]}
expected.update({frozenset(((a,u),(b,v))):w for a,b,u,v,w in g['links']})
E2={frozenset(loc[a]for a in e):v for e,v in E.items()}
assert expected==E2 and Counter(E.values())=={4:264,5:60}
assert Counter(le.values())=={4:24,5:4}
for L in (24,36):
 X=list(product(range(L),range(1,L+1)));B={}
 wrap=lambda a:(a[0]%L,(a[1]-1)%L+1)
 for a in X:
  x,y=a
  for b in ((x+1,y),(x,y+1)):B[frozenset((a,wrap(b)))]=4
  b=wrap(partner(a));assert wrap(partner(b))==a;B[frozenset((a,b))]=5
 assert Counter(B.values())=={4:2*L*L,5:L*L//2}
 def tile(a):return a[0]//12,(a[1]-1)//12
 internal=Counter(v for e,v in B.items()if len({tile(a)for a in e})==1)
 assert internal=={4:264*(L//12)**2,5:60*(L//12)**2}
print('literal orthogonal dimer involution side/dimer 264/60 internal, 24/12 crossing allocation, torus L24/36 PASS')
