from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import lcm
import numpy as np,hashlib,json
assert __debug__
# actual honeycomb NN/NNN weighted graph enumeration within distance-three primitive-cell radius.
def graph(L):
 adj=defaultdict(dict)
 for x,y in product(range(L),repeat=2):
  for dx,dy in[(0,0),(-1,0),(0,-1)]:
   a=(x,y,0);b=((x+dx)%L,(y+dy)%L,1);adj[a][b]=adj[b][a]=1
  for s in (0,1):
   for dx,dy in [(1,0),(0,1),(1,-1)]:
    a=(x,y,s);b=((x+dx)%L,(y+dy)%L,s);adj[a][b]=adj[b][a]=2
 return adj
def patterns(L):
 adj=graph(L);sets={frozenset([(0,0,0)]),frozenset([(0,0,1)])}
 for k in range(1,5):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(5),2))
 for S in sets:
  t=tuple(S);out.add(min(tuple(adj[t[p[i]]].get(t[p[j]],0)for i,j in edges)for p in permutations(range(5))))
 return sorted(out),len(sets)
p,n=patterns(12);print('patterns',len(p),n,flush=True)
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import sqrt
ss=np.arange(1024);z=np.array([[(i>>j&1)*2-1 for j in range(10)] for i in ss])
basis=[]
for a in range(32):
 for b in range(a,32):
  if a.bit_count()+b.bit_count()==5:basis.append((a|(b<<5),b|(a<<5)))
# normalized symmetric M=0 is sufficient for SU2 integer total spin.
R=np.zeros((1024,len(basis)))
for i,(a,b) in enumerate(basis):
 R[a,i]=R[b,i]=1 if a==b else 1/sqrt(2)
ops={}
for i,j in combinations(range(10),2):
 f=((ss>>i)^(ss>>j))&1
 v=R.T@( (1-2*f)[:,None]*R/4+f[:,None]*R[ss^(f*((1<<i)|(1<<j)))]/2)
 ops[i,j]=v
for J in [.25,.3]:
 vals=[]
 c=(3*J+1/(4*J))/2
 for pat in p:
  H=-c*sum(ops[i,i+5] for i in range(5))
  for (i,j),k in zip(combinations(range(5),2),pat):
   w=(0,1,J)[k]/2
   H+=w*(ops[i,j]+ops[i+5,j+5]-ops[i,j+5]-ops[j,i+5])
  vals.append((np.linalg.eigvalsh(H)[0]/5,pat))
 print(J,'worst',min(vals),'screen',sorted(vals)[:10],flush=True)
