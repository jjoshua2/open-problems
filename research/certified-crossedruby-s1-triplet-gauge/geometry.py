from itertools import product,combinations
from collections import Counter,defaultdict
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
for L in (4,6,8):
 R=set(product(range(L),repeat=2));N=6*L*L
 tets={}
 for p in R:
  for i,d in enumerate(D[:3]):
   q=tuple((a+b)%L for a,b in zip(p,d))
   k=(p,q)if p<q else(q,p);assert k not in tets
   tets[k]={(p,i),(p,(i+1)%6),(q,(i+3)%6),(q,(i+4)%6)}
 adj=defaultdict(list);E=Counter()
 for t,S in tets.items():
  assert len(S)==4
  for x in S:adj[x].append(t)
  E.update(frozenset(e)for e in combinations(S,2))
 assert len(tets)==N//2 and len(adj)==N and set(E.values())=={1} and len(E)==3*N
 assert all(len(x)==2 for x in adj.values())
 centers=defaultdict(set)
 for x,(a,b) in adj.items():centers[a].add(b);centers[b].add(a)
 assert all(len(x)==4 for x in centers.values())
 tri=set()
 for t,ns in centers.items():
  for a,b in combinations(ns,2):
   if b in centers[a]:tri.add(tuple(sorted((t,a,b))))
 cnt=Counter();roles=defaultdict(Counter)
 for T in tri:
  inner={}
  for a,b in combinations(T,2):
   SP=tets[a]&tets[b];assert len(SP)==1
   inner[frozenset((a,b))]=next(iter(SP))
  assert len(set(inner.values()))==3
  block=set()
  for a in T:
   cnt[a]+=1;S=tets[a];p={v for k,v in inner.items()if a in k}
   assert len(p)==2 and p<=S
   q=S-p;block.update(S)
   roles[frozenset(p)]['ring']+=1;roles[frozenset(q)]['outer']+=1
   for e in product(p,q):roles[frozenset(e)]['spoke']+=1
  assert len(block)==9
 assert cnt=={t:2 for t in tets} and len(tri)==N//3
 kinds=Counter(tuple(roles[e][k]for k in ('ring','spoke','outer'))for e in E)
 assert set(roles)==set(E) and kinds=={(1,0,1):N,(0,2,0):2*N}
 print(L,N,'tetra',len(tets),'triangles',len(tri),'role',kinds,'PASS')
