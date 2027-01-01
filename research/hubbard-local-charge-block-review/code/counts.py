from itertools import product
from fractions import Fraction
from math import sqrt

def check(L, periodic):
    many=0
    worst_pres=0
    worst_dec=0
    worst_inc=0
    for x in product(range(4), repeat=L):
        if sum(a.bit_count() for a in x)!=L:
            continue
        m=x.count(3)
        assert m==x.count(0)
        counts=[0,0,0]  # decrease, preserve, increase
        bonds=[(i,i+1) for i in range(L-1)] + ([(L-1,0)] if periodic else [])
        for i,j in bonds:
            for a,b in [(x[i],x[j]), (x[j],x[i])]:
                for bit in (1,2):
                    if a & bit and not b & bit:
                        r=(b+bit==3)-(a==3)
                        counts[r+1]+=1
        if m:
            worst_pres=max(worst_pres, counts[1]/m)
            worst_dec=max(worst_dec, counts[0]/m)
        else:
            assert counts[1]==0 and counts[0]==0
        worst_inc=max(worst_inc, counts[2])
        assert counts[1] <= 4*m
        assert counts[0] <= 4*m
        assert counts[2] <= 2*len(bonds)
        many += 1
    print(('P' if periodic else 'O'), L, 'patterns', many, 'max pres/m', worst_pres, 'max dec/m', worst_dec, 'max inc', worst_inc, 'bonds', (L if periodic else L-1))

for L in (4,6,8,10):
    check(L, True)
    check(L, False)

# constants
def c_of(U):
    return (sqrt(U*U+16)-U)/4

for U in [0,1,2,4,8,12]:
    c=c_of(U)
    alpha=c*c/256
    lhs=c-4*alpha-2*sqrt(8*alpha)
    rhs=2*sqrt(8*alpha)
    print('U',U,'c',c,'alpha',alpha,'lhs',lhs,'rhs',rhs,'gap',lhs-rhs,'c<=1',c<=1)

# exact comparison using rationals for the inequality c - c^2/64 - c/sqrt(2) >= 0
# lhs - rhs = c - 4*alpha - 4*sqrt(8*alpha)
# 4*alpha = c^2/64
# sqrt(8*alpha)=sqrt(8*c^2/256)=c/sqrt(32)=c/(4*sqrt(2))
# 4*sqrt(8*alpha)= c/sqrt(2)
print('identity check done')

import math
print('1-pi/4', 1-math.pi/4)
print('pi(sqrt2-1)/4', math.pi*(math.sqrt(2)-1)/4)
print('c(U=4)', c_of(4), 'sqrt2-1', math.sqrt(2)-1)
