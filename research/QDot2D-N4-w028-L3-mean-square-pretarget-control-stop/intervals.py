from fractions import Fraction as Q
from functools import reduce
from math import isqrt
S=10**50; ZERO=(0,0)
def ceil(a,b): return -((-a)//b)
def pt(x):
    x=Q(x);return x.numerator*S//x.denominator,ceil(x.numerator*S,x.denominator)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def sc(x,k):
    assert type(k)==int
    return (x[0]*k,x[1]*k) if k>=0 else (x[1]*k,x[0]*k)
def mul(x,y):
    z=[a*b for a in x for b in y];return min(z)//S,ceil(max(z),S)
def div(x,y):
    assert y[0]>0
    return min(a*S//b for a in x for b in y),max(ceil(a*S,b) for a in x for b in y)
def sq(x):
    lo=min(a*a for a in x) if x[0]*x[1]>0 else 0;hi=max(a*a for a in x)
    return lo//S,ceil(hi,S)
def ipsum(xs):return reduce(add,xs,ZERO)
def contains(x,y):return Q(x[0],S)<=Q(y)<=Q(x[1],S)
def atan(d,N):
    z=ipsum(pt(Q((-1)**j,(2*j+1)*d**(2*j+1))) for j in range(N))
    rem=ceil(S,(2*N+1)*d**(2*N+1))
    return (z[0]-rem,z[1]) if N%2 else (z[0],z[1]+rem)
def constants(omega):
    pi=sub(sc(atan(5,100),16),sc(atan(239,45),4))
    rr=div(pt(omega),pi)
    root=(isqrt(rr[0]*S),isqrt(rr[1]*S)+1)
    return pi,sc(root,2)
def expneg(n,d):
    assert n>=0 and d>0
    k=0
    while n>d:d*=2;k+=1
    term=total=pt(1)
    for j in range(1,101):
        term=mul(term,pt(Q(n,d*j)));total=add(total,term)
    tail=mul(term,pt(Q(n,d*101)));total=(total[0],total[1]+2*tail[1])
    out=div(pt(1),total)
    for j in range(k):out=sq(out)
    return out
