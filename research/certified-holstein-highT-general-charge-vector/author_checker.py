from fractions import Fraction as F
from itertools import product
from math import comb,factorial
# Exact CAR calibration on three-site chain. Species modes up0..2/down3..5.
L=3
edges=((0,1),(1,0),(1,2),(2,1))
def op(s,j,create):
    if bool(s>>j&1)==create:return None
    sg=(-1)**((s&((1<<j)-1)).bit_count())
    return s^(1<<j),sg
def apply_seq(states,seq):
    for j,c in reversed(seq):
        out={}
        for s,w in states.items():
            a=op(s,j,c)
            if a:out[a[0]]=out.get(a[0],0)+w*a[1]
        states=out
    return states
def trace_word(seq,M,p,q):
    ans=0
    for x in range(1<<(2*L)):
        if (x&7).bit_count()!=p or (x>>L).bit_count()!=q:continue
        states=apply_seq({x:1},M)
        for head,tail in reversed(seq):
            ns={}
            for sig in (0,1):
                out=apply_seq(states,[(head+sig*L,True),(tail+sig*L,False)])
                for y,w in out.items():ns[y]=ns.get(y,0)+w
            states=ns
        ans+=states.get(x,0)
    return ans
M_one=[(0,True),(2,False)]
M_flip=[(0,True),(L+0,False),(L+2,True),(2,False)]
for name,M,mmin in [('one-particle',M_one,2),('spin-flip',M_flip,4)]:
    for m in range(mmin+1):
        vals=[trace_word(seq,M,1,1) for seq in product(edges,repeat=m)]
        if m<mmin:assert all(v==0 for v in vals)
        else:assert any(v!=0 for v in vals)
        print(name,'hop count',m,'nonzero words',sum(v!=0 for v in vals),'signed total',sum(vals))
# Exact obstruction: uniform fixed N spinless density covariance t=0.
for V,N in [(8,4),(16,4),(64,32)]:
    p=F(comb(V-1,N-1),comb(V,N));p2=F(comb(V-2,N-2),comb(V,N))
    assert p2-p*p==-p*(1-p)/(V-1)
    print('canonical density covariance',V,N,p2-p*p)
Q=F(283,300);Qp=(1+Q)/2
assert Q<Qp<1
for K in (2,4,6):
 for n in (1,4,16):
    # finite partial sum under complete generating function tail upper
    lhs=sum(F(comb(m+K-1,K-1))*Q**m for m in range(n,n+50))
    rhs=(Q/Qp)**n/(1-Qp)**K
    assert lhs<rhs
print('exact checks pass')
