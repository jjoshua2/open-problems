from itertools import combinations
from collections import defaultdict
# Literal doped no-double counterexample (3x4 periodic f=5), two holes.
X,Y=3,4;V=X*Y;F=5;M=(1<<V)-1
E=[(i,j)for i,j in combinations(range(V),2)if min(abs(i%X-j%X),X-abs(i%X-j%X))+min(abs(i//X-j//X),Y-abs(i//X-j//X))==1]
# A single Q with one doublon and three empty sites, e.g. two neighboring empties.
for double in range(V):
 neigh=[j if i==double else i for i,j in E if double in (i,j)]
 holes=set(neigh[:3]);S=[i for i in range(V)if i!=double and i not in holes]
 assert len(S)==8
 up=set(S[:4])|{double};dn=set(S[4:])|{double}
 returns=set()
 for i in holes:
  for spin in range(2):
   a,b=set(up),set(dn);u=(a,b)[spin];u.remove(double);u.add(i)
   assert not a&b and len(a)==len(b)==5
   returns.add((tuple(sorted(a)),tuple(sorted(b))))
 assert len(returns)==6
 print("doped D0 unsupported: one Q with",len(returns),"returns; double",double,"holes",sorted(holes))
 break
