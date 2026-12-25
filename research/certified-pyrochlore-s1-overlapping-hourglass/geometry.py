from itertools import product,combinations
from collections import defaultdict,Counter
from fractions import Fraction as F
# Diamond tetra vertices A/B, spin on each directed edge indexed by A site and direction.
# Explicit finite compatible torus checks supplements general incidence proof.
for L in (3,4,6):
 unit=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
 sites=list(product(range(L),repeat=3));tet=defaultdict(set)
 for a in sites:
  for i,d in enumerate(unit):
   x=(a,i)
   tet[(0,a)].add(x);tet[(1,tuple((u+v)%L for u,v in zip(a,d)))].add(x)
 assert len(tet)==2*L**3 and all(len(v)==4 for v in tet.values())
 adj=defaultdict(list);E=set()
 for k,v in tet.items():
  for a in v:adj[a].append(k)
  E.update(frozenset(e)for e in combinations(v,2))
 assert len(adj)==4*L**3 and len(E)==3*len(adj)
 hg={}
 for a,k in adj.items():
  assert len(k)==2 and set(tet[k[0]])&set(tet[k[1]])=={a}
  b=Counter()
  for t in k:
   for i,j in combinations(tet[t],2):b[frozenset((i,j))]+=4 if a in (i,j) else 2
  hg[a]=b
 tot=Counter()
 for b in hg.values():tot.update(b)
 assert tot=={e:12 for e in E}
 triple=Counter();count=Counter();n=0
 for t,v in tet.items():
  for centers in combinations(v,3):
   group=Counter();sp=set()
   for a in centers:
    count[a]+=1;group.update(hg[a])
    for e in hg[a]:sp.update(e)
   assert len(sp)==13
   # central pair weight 6 + 2 per selected endpoint; outer bonds weights 4 / 2
   for i,j in combinations(v,2):assert group[frozenset((i,j))]==6+2*((i in centers)+(j in centers))
   assert sorted(group.values()).count(4)==9 and sorted(group.values()).count(2)==9
   triple.update(group);n+=1
 assert n==2*len(adj) and count=={s:6 for s in adj}
 assert triple=={e:72 for e in E}
 print('literal periodic diamond graph',L,'spins',len(adj),'clusters',n,'all bonds exact weight72/12=6 PASS')
# Spin1 tensor triples multiplicities from literal m_z census using differences.
m=Counter(sum(x)for x in product(range(-1,2),repeat=3))
mult={j:m[j]-m[j+1]for j in range(4)}
assert mult=={0:1,1:3,2:2,3:1} and sum((2*j+1)*v for j,v in mult.items())==27
orbit=Counter(tuple(sorted(a))for a in product(range(4),repeat=3))
assert len(orbit)==20 and sum(orbit.values())==64
print('all 64 outer spin sectors, 20 permutations; multiplicities',mult)
