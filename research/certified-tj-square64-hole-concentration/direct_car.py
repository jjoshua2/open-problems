from itertools import combinations,product
from collections import Counter
# Independent projected full-spin calibration: 3x3 periodic, 3 holes, spin3+3, union all full rows/cols.
N=9;h=3;full=(1<<N)-1
E={tuple(sorted((x+3*y, (x+dx)%3+3*((y+dy)%3))))for x,y in product(range(3),repeat=2)for dx,dy in ((1,0),(0,1))}
assert len(E)==18
P={sum(1<<(x+3*y)for x,y in t)for t in [tuple((x,y)for x in range(3))for y in range(3)]+[tuple((x,y)for y in range(3))for x in range(3)]}
assert len(P)==6
def occ(s):
 return sum(1<<i for i in range(N)if (s>>(2*i))&3)
def hop(s,i,j,spin):
 # i destination empty, j occupied matching spin.
 if (s>>(2*i))&3 or not (s>>(2*j+spin))&1:return None
 a,b=2*j+spin,2*i+spin
 p=(-1)**((s&((1<<a)-1)).bit_count());t=s^(1<<a);p*=(-1)**((t&((1<<b)-1)).bit_count());t^=1<<b
 assert occ(t)==((occ(s)^(1<<i))^(1<<j))
 return t,p
def masknb(m):
 return {m^(1<<i)^(1<<j)for i,j in E if ((m>>i)&1)!=((m>>j)&1)}
states={}
for H in combinations(range(N),h):
 m=sum(1<<i for i in H);occset=sorted(set(range(N))-set(H))
 for u in combinations(occset,3):
  v=set(occset)-set(u);s=sum(1<<(2*i)for i in u)+sum(1<<(2*i+1)for i in v);states[s]=m
assert len(states)==1680
M={};D={}
for s,m in states.items():
 v=[]
 for i,j in E:
  for a,b in ((i,j),(j,i)):
   for sp in (0,1):
    z=hop(s,a,b,sp)
    if z:v.append(z)
 assert len({t for t,p in v})==len(v) and {states[t]for t,p in v}==masknb(m) and len(v)==len(masknb(m))
 if m in P:M[s]={t for t,p in v if states[t]not in P}
 else:D[s]={t for t,p in v if states[t]in P}
for s,ys in M.items():
 m=states[s];assert all(s in D[t]for t in ys)
 assert sum(len(D[t])for t in ys)==sum(len(masknb(y)&P)for y in masknb(m)-P)
print('direct projected CAR full 1680 spin states, cross incidence and spin-row Gram sum exact PASS')
