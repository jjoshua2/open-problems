"""Exact independent test of weighted-orbit Pauli filling vs expanded enumeration."""
from fractions import Fraction as Q
import random
r=random.Random(20261224)
for _ in range(2000):
    n=r.randint(1,80); v=[Q(r.randint(-100,100),r.randint(1,20)) for i in range(n)]; c=[r.randint(1,48) for i in range(n)]
    m=r.randint(1,sum(c)); expanded=sum(sorted(x for x,k in zip(v,c) for _ in range(k))[:m],Q(0))
    remaining=m;weighted=Q(0)
    for x,k in sorted(zip(v,c)):
        t=min(k,remaining);weighted+=t*x;remaining-=t
        if remaining==0:break
    assert weighted==expanded
print('2000 exact weighted Pauli filling tests passed')
