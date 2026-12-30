# Independent rational fixed-point scalar proof for previously certified AP8 class.
from fractions import Fraction as F
from math import isqrt
D=10**45
def sqrt_bounds(x):
    z=isqrt(x.numerator*D*D//x.denominator)
    return F(z,D),F(z+1,D)
rt= sqrt_bounds(F(2))
a=(2-rt[1],2-rt[0]);b=(2+rt[0],2+rt[1])
def roots(y):
    return [(sqrt_bounds(y+l)[0],sqrt_bounds(y+h)[1]) for l,h in [a,b]]
def deriv(y):
    R=roots(y);return F(8,9)-sum(1/l for l,h in R), F(8,9)-sum(1/h for l,h in R)
lo,hi=F(0),F(8)
assert deriv(lo)[1]<0<deriv(hi)[0]
n=0
while hi-lo>F(1,10**35):
    mid=(hi+lo)/2
    l,h=deriv(mid)
    if h<0:lo=mid
    elif l>0:hi=mid
    else:raise RuntimeError('ambiguous')
    n+=1
assert deriv(lo)[1]<0<deriv(hi)[0]
Elo=-F(9,2)+F(8,9)*lo-2*sum(h for l,h in roots(hi))
Ehi=-F(9,2)+F(8,9)*hi-2*sum(l for l,h in roots(lo))
def down(x):x*=10**12;return x.numerator//x.denominator
ticks=[down(Elo),-down(-Ehi)]
assert ticks==[-10691606481268,-10691606481267]
print('strict convex AP8 scalar derivative bracket',lo,hi,'bisections',n,'exact outward ticks',ticks)
