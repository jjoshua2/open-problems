from itertools import product,combinations,combinations_with_replacement
from collections import defaultdict,Counter
from fractions import Fraction as F
W,U,V=1364,438,200
L=F(-3293,2000);assert W+2*U+2*V==2640 and L>F(-413,250)
for n in (3,4,6):
 sites=list(product(range(n),repeat=3));unit=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)];tet=defaultdict(set)
 for a in sites:
  for i,d in enumerate(unit):
   x=(a,i);tet[(0,a)].add(x);tet[(1,tuple((i+j)%n for i,j in zip(a,d)))].add(x)
 adj=defaultdict(list)
 for t,v in tet.items():
  assert len(v)==4
  for a in v:adj[a].append(t)
 allE={frozenset(e)for v in tet.values()for e in combinations(v,2)}
 assert len(adj)==4*n**3 and len(allE)==3*len(adj)
 total=Counter()
 for t,c in tet.items():
  block=set(c);H=Counter({frozenset(e):W for e in combinations(c,2)})
  subgroups=[]
  for a in c:
   t0=next(k for k in adj[a]if k!=t);out=tet[t0]-{a}
   assert not (block&out);block.update(out)
   v=Counter({frozenset((a,b)):U for b in out})
   v.update({frozenset(e):V for e in combinations(out,2)});H.update(v);subgroups.append(v)
  assert len(block)==16 and len(H)==30
  total.update(H)
  assert 3*W%4==0
  triple=[]
  for omit in range(4):
   lo=Counter({frozenset(e):3*W//4 for e in combinations(c,2)})
   for j,v in enumerate(subgroups):
    if j!=omit:lo.update(v)
   triple.append(lo)
  trsum=Counter()
  for x in triple:trsum.update(x)
  assert trsum=={e:3*w for e,w in H.items()}
 assert total=={e:W+2*U+2*V for e in allE}
 print('weighted cactus exact periodic cover',n,'spins',len(adj),'groups',len(tet),'weight',W+2*U+2*V,'subset identity PASS')
for k in (3,4):
 a=Counter(tuple(sorted(x))for x in product(range(4),repeat=k))
 assert len(a)==(20 if k==3 else 35) and sum(a.values())==4**k
 print('all',4**k,'ordered outer sectors covered by',len(a),'permutation representatives')
print('Energy norm',2*(W+2*U+2*V),'physical lower',L,'raw',4*L,'strict gain',L-F(-413,250))
