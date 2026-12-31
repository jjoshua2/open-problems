"""Exact finite-volume labelled embedding identities for the LTS star+crown certificate.
No claim that arbitrary rectangular tori possess every point symmetry. Average embeddings, not states.
"""
from itertools import product, permutations, combinations
from collections import Counter, defaultdict
from fractions import Fraction as F
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
U=(2,1,0,3,5,4,6,7,9,8) # 0<->2,4<->5,8<->9
T=(9,7,8,6,4,5,3,1,2,0)

def check(ext):
 def shift(x,d,s):return tuple((u+s*v)%w for u,v,w in zip(x,d,ext))
 cells=list(product(*(range(n) for n in ext)));vertices=[(s,x) for x in cells for s in (0,1)]
 def step(v,i):s,x=v;return 1-s,shift(x,D[i],1-2*s)
 def spin(v,i):s,x=v;return (x if s==0 else shift(x,D[i],-1),i)
 def tet(v):return frozenset(spin(v,i) for i in range(4))
 def path(v,p): # center v, table in PR #300513, direction assignment d0,d1,d2,d3
  d0,d1,d2,d3=p;u,w=step(v,d1),step(v,d2)
  labs=(spin(u,d0),spin(u,d2),spin(u,d3),spin(v,d1),spin(v,d0),spin(v,d3),spin(v,d2),spin(w,d1),spin(w,d3),spin(w,d0))
  assert len(set(labs))==10
  assert frozenset(labs[:4])==tet(u) and frozenset(labs[3:7])==tet(v) and frozenset(labs[6:])==tet(w)
  return labs,u,w
 star=Counter();crown=Counter();h1=Counter();bias=Counter();com=defaultdict(Counter);central=defaultdict(set);neighbors=defaultdict(set)
 # Identically labelled path distribution over all 24 permutations, both sublattices and translations.
 for v in vertices:
  for p in permutations(range(4)):
   labs,u,w=path(v,p);star[labs]+=1
   support=frozenset(labs[:7]);pair=frozenset((u,v));key=(pair,labs[3]);central[key].update((u,v))
   assert len(support)==7
   ext_tets={x for x in vertices if tet(x)&support}-{u,v}
   assert len(ext_tets)==6 and w in ext_tets
   neighbors[key].update(ext_tets)
   # Sum of commutators with tetrahedra 0 and 1 plus six times tetrahedron 2.
   com[key][u]+=1;com[key][v]+=1;com[key][w]+=6
   for i,j in combinations(labs[3:7],2):h1[tuple(sorted((i,j)))]+=1
   bias[tuple(sorted((labs[3],labs[6])))]+=1;bias[tuple(sorted((labs[4],labs[5]))) ]-=1
   # For each orientation, generate the six crown segments, and their exact ordered labels.
   # In a ring, the path middle vertex is each successive corner; d0 is the third ring direction.
   ds=p[:3]*2;cur=v;ring=[]
   for d in ds:ring.append(cur);cur=step(cur,d)
   assert cur==v and len(set(ring))==6 and len(set.union(*(set(tet(x)) for x in ring)))==18
   for j,x in enumerate(ring):
    d1=ds[(j-1)%6];d2=ds[j];d0=ds[(j+1)%6]
    ll,_,_=path(x,(d0,d1,d2,p[3]));crown[ll]+=1
 assert crown==Counter({k:6*v for k,v in star.items()})
 assert star==Counter({tuple(k[i] for i in U):v for k,v in star.items()})
 assert star==Counter({tuple(k[i] for i in T):v for k,v in star.items()})
 assert all(x==0 for x in bias.values())
 assert len(h1)==3*4*len(cells) and set(h1.values())=={24}
 for key,counts in com.items():
  assert len(central[key])==2 and len(neighbors[key])==6
  assert set(counts)==central[key]|neighbors[key] and len(set(counts.values()))==1
 # O on the 7 spins is averaged over S3 simultaneous permutations and triple exchange.
 # For any fixed central unordered tetra pair, the ordered triples are aligned by direction;
 # all 12 oriented descriptions differ only by those permutations. Check actual tuples.
 bypair=defaultdict(list)
 for labs,count in star.items():
  support=frozenset(labs[:7]);bypair[support].append(labs[:7])
 for support,vs in bypair.items():
  a=vs[0];allowed=set()
  left=[0,1,2];right=[4,6,5]
  for p in permutations(range(3)):
   for f in range(2):
    r=list(range(7))
    for i,j in enumerate(p):r[i],r[right[i]]=(right[j],j) if f else (j,right[j])
    allowed.add(tuple(a[i] for i in r))
  assert set(vs)==allowed,(ext,len(vs),len(allowed))
 return len(cells)*4,len(star),sum(crown.values()),len(bypair)

if __name__=='__main__':
 for e in [(2,2,3),(2,2,4),(2,2,6),(2,4,6),(3,3,3),(4,4,4)]:print(e,check(e),flush=True)
