import numpy as np
from itertools import combinations,permutations,product
from collections import defaultdict
from math import sqrt
J=.8;c=.5+J*J
def graph(L):
 adj=defaultdict(dict)
 for x,y in product(range(L),repeat=2):
  a=(x,y)
  for dx,dy in [(1,0),(0,1)]:
   b=((x+dx)%L,(y+dy)%L);adj[a][b]=adj[b][a]=1
  if y%2==0:
   b=((x+1)%L,(y+(1 if x%2==0 else -1))%L);adj[a][b]=adj[b][a]=2
 return adj
def pats(k,L=12):
 adj=graph(L);sets={frozenset([(x,y)])for x,y in product(range(2),repeat=2)}
 for _ in range(k-1):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(k),2))
 for S in sets:
  t=tuple(S);A=[[adj[u].get(v,0)for v in t]for u in t]
  colors=[(r.count(1),r.count(2))for r in A];bins=[[i for i in range(k)if colors[i]==b]for b in sorted(set(colors))]
  out.add(min(tuple(A[p[i]][p[j]]for i,j in edges)for pp in product(*(permutations(b)for b in bins))for p in [sum(pp,())]))
 return sorted(out),len(sets)
for k in range(2,7):
 D=1<<k;ss=np.arange(D*D);ors=[]
 for a in range(D):
  for b in range(a,D):
   if a.bit_count()+b.bit_count()==k:ors.append((a|(b<<k),b|(a<<k)))
 R=np.zeros((D*D,len(ors)))
 for i,(a,b)in enumerate(ors):R[a,i]=R[b,i]=1 if a==b else 1/sqrt(2)
 ops={}
 for i,j in combinations(range(2*k),2):
  f=((ss>>i)^(ss>>j))&1;ops[i,j]=R.T@((1-2*f)[:,None]*R/4+f[:,None]*R[ss^(f*((1<<i)|(1<<j)))]/2)
 ps,n=pats(k);vals=[]
 for pat in ps:
  Q=-c*sum(ops[i,i+k]for i in range(k))
  for(i,j),t in zip(combinations(range(k),2),pat):
   w=(0,J,1)[t]/2;Q+=w*(ops[i,j]+ops[i+k,j+k]-ops[i,j+k]-ops[j,i+k])
  vals.append((np.linalg.eigvalsh(Q)[0]/k,pat))
 print(k,len(ps),n,'worst',sorted(vals)[:10],flush=True)
