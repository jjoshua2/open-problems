from itertools import product,combinations
from collections import defaultdict,Counter
from fractions import Fraction as F
# Actual checkerboard: all square grid side bonds and both diagonals only in parity-even plaquettes.
for L in (6,8,10):
 sites=list(product(range(L),repeat=2));N=len(sites)
 p=lambda x,y:(x%L,y%L)
 def corners(x,y):return {p(x,y),p(x+1,y),p(x,y+1),p(x+1,y+1)}
 tet={(x,y):corners(x,y)for x,y in sites if (x+y)%2==0}
 adj=defaultdict(list);E=Counter()
 for t,v in tet.items():
  assert len(v)==4
  for x in v:adj[x].append(t)
  E.update(frozenset(e)for e in combinations(v,2))
 assert len(tet)==N//2 and len(adj)==N and set(E.values())=={1}
 assert len(E)==3*N and all(len(v)==2 for v in adj.values())
 # independent literal Hamiltonian from side links + diagonals
 e={frozenset((p(x,y),p(x+1,y)))for x,y in sites}|{frozenset((p(x,y),p(x,y+1)))for x,y in sites}
 for x,y in tet:
  e|={frozenset((p(x,y),p(x+1,y+1))),frozenset((p(x+1,y),p(x,y+1)))}
 assert e==set(E)
 # Original H_i hourglass and overlapping triple cover.
 hg={}
 for a,ts in adj.items():
  assert tet[ts[0]]&tet[ts[1]]=={a}
  hg[a]=Counter()
  for t in ts:
   for i,j in combinations(tet[t],2):hg[a][frozenset((i,j))]+=4 if a in (i,j) else 2
 hsum=Counter()
 for v in hg.values():hsum.update(v)
 assert hsum=={e:12 for e in E}
 groups=Counter();n=0
 quad=Counter();w,u,v=1364,438,200
 for t,verts in tet.items():
  for selected in combinations(verts,3):
   c=set(verts);k=Counter()
   for a in selected:
    t0=next(x for x in adj[a]if x!=t);outer=tet[t0]-{a}
    assert not(c&outer);c.update(outer);k.update(hg[a])
   assert len(c)==13
   groups.update(k);n+=1
  c=set(verts);k=Counter({frozenset(e):w for e in combinations(verts,2)})
  for a in verts:
   t0=next(x for x in adj[a]if x!=t);outer=tet[t0]-{a};assert not(c&outer);c.update(outer)
   for b in outer:k[frozenset((a,b))]+=u
   for e in combinations(outer,2):k[frozenset(e)]+=v
  assert len(c)==16 and len(k)==30
  quad.update(k)
 assert groups=={e:72 for e in E} and n==2*N
 assert quad=={e:2640 for e in E}
 # closed four tetra around each uncrossed square: core ring + 4 outer pairs.
 counts=defaultdict(Counter);motifs=0
 for x,y in sites:
  if (x+y)%2==0:continue
  core=[p(x,y),p(x+1,y),p(x+1,y+1),p(x,y+1)]
  occupied=set(core);group={}
  for a,b in zip(core,core[1:]+core[:1]):
   t,=set(adj[a])&set(adj[b])
   outer=tet[t]-{a,b};assert len(outer)==2 and not(occupied&outer);occupied.update(outer)
   group[frozenset((a,b))]='ring'
   group[frozenset(outer)]='outer'
   for i,j in product((a,b),outer):group[frozenset((i,j))]='spoke'
  assert len(occupied)==12 and len(group)==24
  for e,k in group.items():counts[e][k]+=1
  motifs+=1
 assert motifs==N//2 and set(counts)==set(E)
 kinds=Counter(tuple(counts[e][k]for k in ('ring','spoke','outer'))for e in E)
 assert kinds=={(1,2,1):2*N,(0,4,0):N}
 print('checkerboard',L,'spins',N,'3/4 arm exact cover PASS; loop incidence side (1,2,1) diagonal(0,4,0)',kinds)
