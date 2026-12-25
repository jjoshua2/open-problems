from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict
from math import factorial
import numpy as np
def transition(x,a,b):
    if (x>>b)&1==0 or (x>>a)&1:return None
    # parity of occupied intervening indices, different from source prefix implementation
    lo,hi=sorted((a,b))
    parity=(x & (((1<<hi)-1)^((1<<(lo+1))-1))).bit_count()
    return x^((1<<a)|(1<<b)), (-1)**parity
def matrix(L,a,b):
    A=np.zeros((4**L,4**L),dtype=np.int64)
    for x in range(4**L):
        for spin in range(2):
            t=transition(x,2*a+spin,2*b+spin)
            if t:A[t[0],x]+=t[1]
    return A
A=matrix(2,1,0);G=A.T@A
assert np.array_equal(G@(G-np.eye(16,dtype=np.int64))@(G-2*np.eye(16,dtype=np.int64)),np.zeros_like(G))
assert np.any(G@G-G)
print("spin-summed hop norm squared exactly 2")
for L in (3,4):
    forward=[matrix(L,(j+1)%L,j) for j in range(L)]
    reverse=[M.T for M in forward]
    # independent interleaved direct operator multiplication
    sums=[]
    for Mset in (forward,reverse):
        D=np.zeros(4**L,dtype=np.int64)
        for order in permutations(range(L)):
            P=np.eye(4**L,dtype=np.int64)
            for j in order:P=P@Mset[j]
            D+=np.diag(P)
        sectors=defaultdict(int)
        for x,v in enumerate(D):
            n=tuple(sum((x>>(2*j+s))&1 for j in range(L)) for s in range(2))
            sectors[n]+=int(v)
        sums.append(dict(sectors))
    assert sums[0]==sums[1]
    print("ring",L,"all sector directed traces equal",sums[0])
# Independent count of all closed walks and degree upper; any winding word at length L is straight.
for L in (3,4,5):
    walks={(0,0):1}
    for m in range(1,2*L+1):
        nxt=defaultdict(int)
        for (x,d),c in walks.items():
            for e in (-1,1):nxt[((x+e)%L,d+e)]+=c
        walks=nxt
        assert sum(walks.values())==2**m
        wcount=sum(c for (x,d),c in walks.items() if x==0 and d!=0)
        if m<L:assert not wcount
        if m==L:assert wcount==2
# Separate differentiation of geometric generating function using formal moments.
for z,norm,T in [(2,F(1),F(9,4)),(2,F(283,200),F(3)),(4,F(283,200),F(6)),(6,F(283,200),F(9))]:
    q=z*norm/T
    assert q<1
    for L in (3,4,20,64,512):
        # sum m² q^m = full generating function minus finite sum
        a=q*(1+q)/(1-q)**3-sum((m*m*q**m for m in range(L)),F(0))
        b=q**L*(L*L/(1-q)+2*L*q/(1-q)**2+q*(1+q)/(1-q)**3)
        assert a==b>0
assert 4*F(283,200)/5>1
print("independent exact finite winding and tail controls PASS")
