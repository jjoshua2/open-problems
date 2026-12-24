"""Check local embedding geometry of LTS #300513 / #333166, not its certificate."""
from itertools import product,permutations,combinations
from collections import Counter
import numpy as np
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def check(ext):
 def shift(x,d,sgn):
  return tuple((a+sgn*b)%n for a,b,n in zip(x,d,ext))
 cells=list(product(*(range(n) for n in ext)))
 def step(v,i):
  side,x=v
  return 1-side, shift(x,D[i],1-2*side)
 def incident(v):
  a,x=v
  return {(x if a==0 else shift(x,D[i],-1),i) for i in range(4)}
 spins=[(x,i) for x in cells for i in range(4)]
 idx={s:i for i,s in enumerate(spins)}
 tet=[incident((side,x)) for x in cells for side in (0,1)]
 E=Counter(tuple(sorted((idx[a],idx[b]))) for t in tet for a,b in combinations(t,2))
 assert len(E)==3*len(spins) and set(E.values())=={1}
 # Compare same indexing and same coordinates as verifier.
 A=np.array([(0,4,4),(4,0,4),(4,4,0)],dtype=int)
 T=np.array([(1,1,1),(1,3,3),(3,1,3),(3,3,1)],dtype=int)
 # verifier B is the opposite cell direction of D; test sign choice
 pos=np.array([np.array(c)@A+t for c in cells for t in T])
 shifts=np.array([np.array(c)@(np.array(ext)[:,None]*A) for c in product((-1,0,1),repeat=3)])
 hits=sum((np.sum((pos[None,:,:]-pos[:,None,:]+d)**2,axis=-1)==8).astype(int) for d in shifts)
 assert hits.max()==1
 verified={(i,j) for i in range(len(pos)) for j in range(i+1,len(pos)) if hits[i,j]}
 sign="direct" if set(E)==verified else "inversion"
 flip={idx[(x,i)]:idx[(tuple((-v)%n for v,n in zip(x,ext)),i)] for x,i in spins}
 assert set(E)==verified or {tuple(sorted((flip[a],flip[b]))) for a,b in E}==verified
 # Count ordered local triple orientations around all crowns and stars.
 # Path central vertex v, incoming/outgoing diamond directions a,b,
 # remaining directions c,d; star can use all 24 orders.
 vertices=[(side,x) for x in cells for side in (0,1)]
 C=Counter();S=Counter();ext_tets={}
 for v in vertices:
  for p in permutations(range(4)):
   a,b,c,d=p
   # Every orientation of a star path.
   S[v,p]+=1
   pair=tuple(sorted((v,step(v,a))))
   outer=step(v,b)
   ext_tets.setdefault(pair,Counter())[outer]+=1
   # All 48 directed crowns at each unit cell (2 starts × 24 orders).
   dirs=list(p[:3])*2
   cur=v;vs=[cur]
   for i in dirs:
    cur=step(cur,i);vs.append(cur)
   assert vs[-1]==vs[0] and len(set(vs[:-1]))==6
   assert len(set.union(*(incident(u) for u in vs[:-1])))==18
   for j,u in enumerate(vs[:-1]):
    prev=dirs[(j-1)%6];nxt=dirs[j];third=dirs[(j+1)%6]
    C[u,(prev,nxt,third,d)]+=1
 # Same weighted ensemble of oriented 10-spin path embeddings.
 assert C=={k:6*v for k,v in S.items()}
 for pair,counts in ext_tets.items():
  assert len(counts)==6 and set(counts.values())=={2}
  assert not set(counts)&set(pair)
 return len(spins),sign,len(S),sum(C.values())
if __name__=="__main__":
 for e in [(2,2,3),(2,2,4),(2,2,6),(2,4,6),(3,3,3),(4,4,4)]:
  print(e,check(e))

