import json
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
from pathlib import Path
TBL=json.loads(Path('reference_table.json').read_text())
Q=10**18
def down(x):return F(x.numerator*Q//x.denominator,Q)
def up(x):return -down(-x)
def logpos(x):
    # independently use faster range reduction to sqrt(2) bracket 3/2, and z possibly signed.
    k=0
    while x>F(3,2):x/=2;k+=1
    while x<F(3,4):x*=2;k-=1
    def series(y):
        t=(y-1)/(y+1)
        p=2*sum(t**(2*j+1)/(2*j+1)for j in range(30))
        e=2*abs(t)**61/(61*(1-t*t))
        return p-e,p+e
    l,h=series(x);a,b=series(F(2));return down(l+min(k*a,k*b)),up(h+max(k*a,k*b))
@lru_cache(None)
def coshexp(x):
    assert 0<=x<=64
    t=F(1);v=t
    for j in range(1,41):
        t*=x/F((2*j-1)*2*j);v+=t
    e=t*x/F(81*82)/(1-x/F(83*84))
    return up(v+e)
def sqru(x):
    a=isqrt(x.numerator*Q*Q//x.denominator)
    return F(a+1,Q)
@lru_cache(None)
def sector(w,l):
    a,b=logpos(w);C=coshexp(l*l);V=coshexp(max(a*a,b*b)/4+4*l*l)
    return a,b,[F(1),4*C,3+w+2*sqru(w)*V,4*w*C,w*w]
count=0
for n,rows in TBL.items():
    n=F(n)
    for A,eta,l,w,z in rows:
        A,eta,l,w,z=map(F,(A,eta,l,w,z));a,b,p=sector(w,l)
        assert eta<=a or eta==0==a==b
        val=sum(c*z**i for i,c in enumerate(p))
        independent=logpos(val)[1]/2-n*logpos(z)[0]
        assert A>=independent,(n,w,l,z,A-independent)
        count+=1
print('independent rational log, 40-term cosh tail, sqrt and all reference bounds PASS',count)
