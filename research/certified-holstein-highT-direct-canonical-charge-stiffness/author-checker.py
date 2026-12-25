from fractions import Fraction as F
from itertools import permutations
from math import factorial
def tail(q,L):
    assert 0<q<1 and L>=1
    return q**L*(F(L*L,1)/(1-q)+2*L*q/(1-q)**2+q*(1+q)/(1-q)**3)
for name,z,norm,T in [('spinless chain',2,F(1),F(9,4)),('spinful chain',2,F(283,200),F(3)),('square',4,F(283,200),F(6)),('cubic',6,F(283,200),F(9))]:
    q=z*norm/T
    assert q<1
    for L in (4,20,40,64,128,512):
        assert tail(q,L)-tail(q,L+1)==L*L*q**L
    print(name,'T=',T,'q=',q,'bounds at L64/512',float(T*tail(q,64)),float(T*tail(q,512)))
# Prior threshold comparison and negative control.
assert 4*F(283,200)/F(17,2)<1
assert 4*F(283,200)/5>1
# Independent finite CAR calibration: uniform electronic seam twist on a spinful
# four-site ring, exact all ordered winding-four words at zero onsite Hamiltonian.
# Columns labelled Fock bit configurations, up modes 0..3, down4..7.
L=4
def hop(s,a,b):
    if not(s>>b&1) or s>>a&1:return None
    sign=(-1)**((s&((1<<b)-1)).bit_count())
    y=s^(1<<b);sign*=(-1)**((y&((1<<a)-1)).bit_count())
    return y^(1<<a),sign
def trace_word(seq,p,q):
    ans=0
    for x in range(1<<(2*L)):
        if (x&15).bit_count()!=p or (x>>L).bit_count()!=q:continue
        states={x:1}
        for a,b in reversed(seq):
            nxt={}
            for y,c in states.items():
                for sig in (0,1):
                    out=hop(y,a+sig*L,b+sig*L)
                    if out:
                        v,sgn=out;nxt[v]=nxt.get(v,0)+c*sgn
            states=nxt
        ans+=states.get(x,0)
    return ans
cw=[((j+1)%L,j) for j in range(L)]
ccw=[(b,a) for a,b in cw]
for p,q in ((1,1),(2,1),(2,2),(4,0),(0,0)):
    A=sum(trace_word(w,p,q) for w in permutations(cw))
    B=sum(trace_word(w,p,q) for w in permutations(ccw))
    assert A==B # integer first derivative coefficient i(A-B)=0
    print('CAR winding-four p,q,forward,reverse,second coeff',p,q,A,B,F(-A-B,factorial(L)))
print('all exact checks pass')
