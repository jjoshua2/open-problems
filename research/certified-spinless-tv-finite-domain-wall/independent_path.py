from fractions import Fraction as F
from itertools import product
from collections import defaultdict
L=8
V=list(product(range(L),repeat=2))
def choices(a,b):
 d=(b-a)%L
 if d<4:return [(d,F(1))]
 if d>4:return [(d-L,F(1))]
 return [(4,F(1,2)),(-4,F(1,2))]
count=defaultdict(F)
for (x,y),(u,v) in product(V,repeat=2):
 for dx,px in choices(x,u):
  for dy,py in choices(y,v):
   for order in [(0,1),(1,0)]:
    w=px*py/2
    p=(x,y)
    for axis in order:
     delta=[dx,dy][axis]
     for _ in range(abs(delta)):
      q=list(p);q[axis]=(q[axis]+(1 if delta>0 else -1))%L;q=tuple(q)
      count[tuple(sorted((p,q)))]+=w
      p=q
    assert p==(u,v)
assert len(count)==128 and set(count.values())=={F(128)}
print("all128 undirected bonds exact symmetric shortest-path congestion128, ordered pair sum",sum(count.values()))
# for any ± configuration tau, Q²=N²-2 sum_ordered 1[tau_i!=tau_j].
# each disagree path implies at least one disagree edge, Q²>=N²-256 W where W=# disagree bonds.
# half filling W=2B (# occupied-occupied bonds), Q²>=N²-512 B.
# verify exact site/degree counts for deterministic all strips and fixed number random samples using integer counts.
import random
rng=random.Random(20261225)
for occ in [{(x,y) for x,y in V if x<4},{(x,y) for x,y in V if (x+y)%2},*[set(rng.sample(V,32)) for _ in range(1000)]]:
 tau={p:(1 if p in occ else -1)*(-1)**sum(p) for p in V}
 Q=sum(tau.values());B=sum(p in occ and q in occ for p,q in count);W=sum(tau[p]!=tau[q] for p,q in count)
 assert W==2*B and Q*Q>=64**2-512*B
print("domain-wall normalization and finite integer diagonal configuration checks PASS")
