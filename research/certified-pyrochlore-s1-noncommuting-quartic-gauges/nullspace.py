from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
import sympy as sp
unit=[tuple(int(i==j)for i in range(4))for j in range(4)]
core=unit
outer=[tuple(tuple(2*a-b for a,b in zip(unit[i],unit[j]))for j in range(4)if j!=i)for i in range(4)]
V=core+[v for group in outer for v in group]
nodes=[(i,)for i in range(4)]+[tuple(V.index(v)for v in group)for group in outer]
def canonical(m):
 ans=[]
 for p in permutations(range(4)):
  for inv in (1,-1):
   W={i:tuple(inv*V[i][j]+(2 if inv==-1 and k==0 else 0)for k,j in enumerate(p))for e in m for i in e}
   z=min(W.values());a=tuple(x//2*2 for x in z);assert sum(a)==0
   ans.append(tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(W[j],a))for j in e))for e in m)))
 return min(ans)
P=[tuple(p)+tuple(i+4 for i in p)for p in permutations(range(4))]
pairs=list(combinations(range(8),2));M=set(combinations_with_replacement(pairs,2));orb=[]
while M:
 m=min(M);o={tuple(sorted(tuple(sorted((a[i],a[j])))for i,j in m))for a in P};assert o<=M;M-=o;orb.append(sorted(o))
def expand(m):
 C=Counter();a,b=m
 for i,j in product(nodes[a[0]],nodes[a[1]]):
  for k,l in product(nodes[b[0]],nodes[b[1]]):
   C[tuple(sorted((tuple(sorted((i,j))),tuple(sorted((k,l))))))]+=1
 return C
def key(m):return ('square'if m[0]==m[1]else 'sym'if set(m[0])&set(m[1])else 'disjoint',canonical(m))
cols=[]
for o in orb:
 D=Counter()
 for m in o:
  for z,k in expand(m).items():D[key(z)]+=k
 cols.append(D)
keys=sorted(set().union(*(set(d)for d in cols)));A=sp.Matrix([[d.get(k,0)for d in cols]for k in keys]);N=A.nullspace()
print('pyrochlore effective nodes',nodes,'orbits',len(orb),'global keys',len(keys),'null',len(N))
for v in N:
 from math import lcm,gcd
 den=lcm(*(x.q for x in v));z=[int(x*den)for x in v];g=gcd(*z);z=[x//g for x in z]
 print('gauge',[(i,k,len(orb[i]),orb[i][0])for i,k in enumerate(z)if k])
