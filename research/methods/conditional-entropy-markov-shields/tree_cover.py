from collections import Counter,deque
from itertools import product,permutations,combinations
from fractions import Fraction as F
# 1D even cycle, spanning path rotate omitted bond uniformly.
for N in (8,12,16):
 E={tuple(sorted((i,(i+1)%N)))for i in range(N)}
 T=E-{(0,N-1)};C=Counter(tuple(sorted(((i+x)%N,(j+x)%N)))for x in range(N)for i,j in T)
 assert set(C)==E and set(C.values())=={N-1}
 print('PASS chain exact tree orbit',N,'edge coeff',F(N-1,N))
# Kagome = line graph of periodic honeycomb. Verify connected tree and actual regular affine orbit.
D=((0,0),(-1,0),(0,-1))
for M in (4,6):
 def hcnear(a):
  x,y,s=a
  return [((x+dx)%M,(y+dy)%M,1)for dx,dy in D]if not s else [((x-dx)%M,(y-dy)%M,0)for dx,dy in D]
 HC=list(product(range(M),range(M),(0,1)))
 he=lambda a,b:tuple(sorted((a,b)))
 KG=sorted({he(a,b)for a in HC for b in hcnear(a)})
 E={tuple(sorted((u,v)))for a in HC for u,v in combinations([he(a,b)for b in hcnear(a)],2)}
 N=len(KG);assert len(E)==2*N
 adj={v:set()for v in KG}
 for a,b in E:adj[a].add(b);adj[b].add(a)
 root=KG[0];visited={root};q=deque([root]);tree=set()
 while q:
  a=q.popleft()
  for b in sorted(adj[a]-visited):visited.add(b);q.append(b);tree.add(tuple(sorted((a,b))))
 assert visited==set(KG)and len(tree)==N-1
 cnt=Counter();ng=0
 for c,u,v in permutations(D):
  for inv in (0,1):
   for i,j in product(range(M),repeat=2):
    def f(a):
     x,y,s=a
     if inv:x,y,s=-x,-y,1-s
     return ((x*(c[0]-u[0])+y*(c[0]-v[0])+s*c[0]+i)%M,(x*(c[1]-u[1])+y*(c[1]-v[1])+s*c[1]+j)%M,s)
    def g(v):return he(*map(f,v))
    assert {tuple(sorted(map(g,e)))for e in E}==E
    cnt.update(tuple(sorted(map(g,e)))for e in tree);ng+=1
 assert set(cnt)==E and len(set(cnt.values()))==1 and F(next(iter(cnt.values())),ng)==F(N-1,len(E))
 print('PASS kagome tree exact uniform edge orbit M',M,'N',N,'coefficient',F(N-1,len(E)))
