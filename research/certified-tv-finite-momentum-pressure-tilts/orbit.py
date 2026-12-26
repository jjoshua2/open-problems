"""Independent 8x8 D4 orbit and Parseval sign controls, integer labels."""
from itertools import product
from collections import Counter
from fractions import Fraction as F
L=8;V=64
def orbit(a,b):
 return {(x%L,y%L)for s,t in product((-1,1),repeat=2)for x,y in [(s*a,t*b),(s*b,t*a)]}
orbits={tuple(sorted(orbit(a,b)))for a,b in product(range(L),repeat=2)}
assert len(orbits)==15 and sum(map(len,orbits))==64
assert Counter(map(len,orbits))=={1:2,2:1,4:9,8:3}
zero=(0,0);Q=(4,4);stripe=tuple(sorted([(0,4),(4,0)]))
assert all(len(o)>=4 for o in orbits if o not in [(zero,),(Q,),stripe])
# Cosine values in Q(sqrt2) as (rational coefficient, sqrt2 coefficient).
cos=[(F(1),F(0)),(F(0),F(1,2)),(F(0),F(0)),(F(0),F(-1,2)),(F(-1),F(0)),(F(0),F(-1,2)),(F(0),F(0)),(F(0),F(1,2))]
for o in sorted(orbits):
 vals={tuple(sum(v)for v in zip(cos[a],cos[b]))for a,b in o}
 assert len(vals)==1
 print(len(o),o[0],next(iter(vals)))
# Parseval direct exact control for deterministic half-filled checkerboard and stripes:
def normed_weight(q,config):
 # evaluate selfinverse mode exactly
 a,b=q;assert a in (0,4)and b in(0,4)
 m=sum(((-1)**((a//4)*x+(b//4)*y))*(2*config[x,y]-1)for x,y in product(range(8),repeat=2))
 return F(m*m,V*V)
checker={(x,y):(x+y)%2 for x,y in product(range(8),repeat=2)}
strip={(x,y):x%2 for x,y in product(range(8),repeat=2)}
assert normed_weight((4,4),checker)==1 and normed_weight(zero,checker)==0
assert normed_weight((4,0),strip)==1 and normed_weight(zero,strip)==0
# A single stripe configuration without D4 averaging has C=1/2, w_stripe=1:
# bound w<=C is valid only for D4 symmetric ensemble, e.g equal orientations each .5.
def C(cfg):
 return F(sum(cfg[x,y]*(cfg[(x+1)%8,y]+cfg[x,(y+1)%8]) for x,y in cfg),V)
assert C(checker)==0 and C(strip)==F(1,2)
print('all15 D4 orbits; stripe bound requires exact D4 invariant Gibbs, not arbitrary stripe configuration')
