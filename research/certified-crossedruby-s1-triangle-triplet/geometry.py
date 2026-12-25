from itertools import product,combinations
from collections import Counter,defaultdict
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
# Independent literal spins and adjacency, reconstruct tetra as maximal four-cliques.
for X,Y in ((4,4),(6,8),(10,6),(16,12),(24,18)):
 R=list(product(range(X),range(Y)));sites=[(p,k)for p in R for k in range(6)]
 N=len(sites);adj={}
 for p,k in sites:
  a={(p,(k+1)%6),(p,(k-1)%6)}
  for j in (k,(k-1)%6):
   q=((p[0]+D[j][0])%X,(p[1]+D[j][1])%Y)
   a.update([(q,(j+3)%6),(q,(j+4)%6)])
  assert len(a)==6;adj[p,k]=a
 assert all(u in adj[v]for u in sites for v in adj[u])
 bonds={frozenset((u,v))for u in sites for v in adj[u]};assert len(bonds)==3*N
 tetra=set()
 for u in sites:
  for t in combinations(adj[u],3):
   if all(x in adj[y]for x,y in combinations(t,2)):tetra.add(frozenset((u,*t)))
 assert len(tetra)==N//2
 E=Counter(frozenset(e)for t in tetra for e in combinations(t,2));assert set(E)==bonds and set(E.values())=={1}
 inc=defaultdict(list)
 for t in tetra:
  for u in t:inc[u].append(t)
 assert set(inc)==set(sites)and all(len(v)==2 for v in inc.values())
 graph=defaultdict(set)
 for u,(a,b) in inc.items():
  assert a&b=={u};graph[a].add(b);graph[b].add(a)
 assert all(len(v)==4 for v in graph.values())
 tris={frozenset((a,b,c))for a in tetra for b,c in combinations(graph[a],2)if c in graph[b]}
 assert len(tris)==N//3 and Counter(t for T in tris for t in T)=={t:2 for t in tetra}
 for T in tris:
  t=list(T);core=[next(iter(a&b))for a,b in combinations(t,2)]
  assert len(set(core))==3 and len(set().union(*t))==9
  for a in t:assert len(a&set(core))==2
 # Crossed-ruby torus primitive tile 8×6 ring centers, at least 2 blocks per direction.
 if X%8==0 and Y%6==0 and X>=16 and Y>=12:
  O={1:(0,-1),0:(0,0),5:(0,0),2:(1,-1),3:(1,-1),4:(1,0)}
  block=lambda u:(((u[0][0]-O[u[1]][0])%X)//8,((u[0][1]-O[u[1]][1])%Y)//6)
  counts=Counter(block(u) for u in sites);assert set(counts.values())=={288}
  interior=Counter()
  crossing=Counter()
  for e in bonds:
   u,v=e;a,b=block(u),block(v)
   if a==b:interior[a]+=1
   else:crossing[a]+=1;crossing[b]+=1
  assert set(interior)==set(counts)==set(crossing)
  assert set(interior.values())=={808} and set(crossing.values())=={112}
 print(X,Y,'N',N,'tetra',len(tetra),'triangles',len(tris),'every site twice every tetra twice exact','tile count',len(counts)if X>=16 else 'n/a',flush=True)
