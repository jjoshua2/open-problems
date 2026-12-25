from itertools import product,permutations,combinations
from collections import deque,Counter
D=((0,0),(-1,0),(0,-1));zero=(0,0)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def det(a,b):return a[0]*b[1]-a[1]*b[0]
for p in permutations(range(3)):
 a=sub(D[p[0]],D[p[1]]);b=sub(D[p[0]],D[p[2]])
 assert abs(det(a,b))==1
 assert all(add((a[0]*x+b[0]*y,a[1]*x+b[1]*y),D[p[0]])==D[p[i]]for i,(x,y)in enumerate(D))
for M in (5,8):
 def mod(v):return(v[0]%M,v[1]%M)
 def e(a,b):return tuple(sorted((a,b)))
 # Direct spin labels (A vertex, edge type). Each tetra (=triangle) unique at A or B.
 V=list(product(range(M),range(M),range(3)));N=len(V)
 edges=set()
 for x,y in product(range(M),repeat=2):
  edges.update(e((x,y,i),(x,y,j))for i,j in combinations(range(3),2))
  B=[(*mod(sub((x,y),D[i])),i)for i in range(3)]
  edges.update(e(a,b)for a,b in combinations(B,2))
 assert len(edges)==2*N
 adj={p:set()for p in V}
 for a,b in edges:adj[a].add(b);adj[b].add(a)
 # DFS order each node has previously visited parent.
 q=[V[0]];vis={V[0]};tree=[]
 while q:
  a=q.pop()
  for b in sorted(adj[a]-vis):
   vis.add(b);tree.append(e(a,b));q.append(b)
 assert len(vis)==N and len(tree)==N-1
 # Label transform for A vertex linear A and direction π, B shift implicit.
 def perm_f(v,p):
  x,y,i=v;a=sub(D[p[0]],D[p[1]]);b=sub(D[p[0]],D[p[2]])
  return (*mod((a[0]*x+b[0]*y,a[1]*x+b[1]*y)),p[i])
 def inv(v):
  x,y,i=v;d=D[i];return (*mod((-x-d[0],-y-d[1])),i)
 fs=[lambda v:( (v[0]+1)%M,v[1],v[2]),lambda v:(v[0],(v[1]+1)%M,v[2]),inv]+[lambda v,p=p:perm_f(v,p)for p in permutations(range(3))]
 for f in fs:assert {e(f(a),f(b))for a,b in edges}==edges
 seen={next(iter(edges))};q=deque(seen)
 while q:
  a,b=q.popleft()
  for f in fs:
   z=e(f(a),f(b))
   if z not in seen:seen.add(z);q.append(z)
 assert seen==edges
 print('Independent kagome edge-transitive automorphism generators and rooted tree',M,N,len(edges),len(tree))
