"""Independent finite translation-sum check for LTS #334943 on QMBL tori."""
from collections import defaultdict
from itertools import product
from fractions import Fraction
import run

def periods(n):
    from math import isqrt
    L=isqrt(n)
    if L*L==n: return (L,0),(0,L)
    m=isqrt(n//3); assert 3*m*m==n
    return (m,m),(-m,2*m)

def check(n,items):
    (a,b),(c,d)=periods(n)
    assert a*d-b*c==n
    def red(p):
        x,y=p
        u=(x*d-y*c)//n; v=(a*y-b*x)//n
        return x-u*a-v*c,y-u*b-v*d
    def sub(p,q):return p[0]-q[0],p[1]-q[1]
    def canon(pairs):
        # a translation orbit, not a rotation orbit. Translate each candidate
        # anchor to zero, then take the lexicographically least finite key.
        return min(tuple(sorted(tuple(sorted(red(sub(x,r)) for x in e)) for e in pairs))
                   for r in {x for e in pairs for x in e})
    assert len({red(p) for p in run.P})==19
    ops=defaultdict(int)
    for f in (0,1):
        for k in range(6):
            ps=[run.turn(run.refl(p) if f else p,k) for p in run.P]
            assert len({red(p) for p in ps})==19
            for w,*idx in items:
                pairs=[(ps[i],ps[j]) for i,j in zip(idx[::2],idx[1::2])]
                ops[canon(pairs)] += 16*w
    want=defaultdict(int)
    for p in [(1,0),(0,1),(1,-1)]:
        want[canon([((0,0),p)])]+=12*run.GRID
    assert {k:v for k,v in ops.items() if v}==dict(want)
    # Each rotated overlap's opposite is the translated sig image.
    # verify labeled equality, not merely support-set equality.
    for k in range(3):
        shift=run.turn((-1,0),k)
        for x,y in run.SITES:
            sig=(1-x,-y)
            assert sig in run.SITES
            q=run.turn(sig,k)
            assert red(run.turn((x,y),k+3))==red((q[0]+shift[0],q[1]+shift[1]))
    print(n,periods(n),"exact base translation identities, injective clusters, odd overlap cancellation PASS")

if __name__=='__main__':
    items,*_=run.integer_data()
    for n in (108,144,300,324,576,900,1764):
        check(n,items)
