"""Exact small seam-response algebra; Hamiltonian/charge-sector validation belongs to caller."""
from fractions import Fraction as F
from math import isqrt

def sqrt_bounds(x,scale=10**40):
    x=F(x);assert x>=0 and isinstance(scale,int) and scale>0
    a=isqrt(x.numerator*scale*scale//x.denominator)
    l=F(a,scale);u=l if l*l==x else F(a+1,scale)
    assert l*l<=x<=u*u
    return l,u

def center(G,H):
    """Real exact 2-vector Gram/H with normalized nonzero seed G00=1."""
    assert G[0][0]==1 and G[0][1]==G[1][0] and H[0][1]==H[1][0]
    g=F(G[0][1]);E=F(H[0][0]);A=F(G[1][1])-g*g
    assert A>=0
    B=F(H[0][1])-g*E;Q=F(H[1][1])-2*g*F(H[0][1])+g*g*E
    if A==0:
        assert B==0 and Q==0
    return E,A,B,Q

def rayleigh(E,A,B,Q,eps):
    E,A,B,Q,eps=map(F,(E,A,B,Q,eps));assert A>=0
    if A==0:assert B==Q==0
    return (E+2*eps*B+eps*eps*Q)/(1+eps*eps*A)

def lower_upper(E,A,B,Q):
    E,A,B,Q=map(F,(E,A,B,Q))
    if A==0:
        assert B==Q==0
        return E,E
    assert A>0
    C=Q-E*A;lo,hi=sqrt_bounds(C*C+4*A*B*B)
    return E+(C-hi)/(2*A),E+(C-lo)/(2*A)

def bracket(E0,A,B0,Q0):
    """Real projected H intervals, exact positive Gram diag(1,A).
    Diagonal monotonicity and offdiagonal magnitude monotonicity bound min eigenvalue.
    """
    el,eh=map(F,E0);bl,bh=map(F,B0);ql,qh=map(F,Q0);A=F(A)
    assert el<=eh and bl<=bh and ql<=qh and A>0
    bmax=max(abs(bl),abs(bh));bmin=0 if bl<=0<=bh else min(abs(bl),abs(bh))
    lo=lower_upper(el,A,bmax,ql)[0];hi=lower_upper(eh,A,bmin,qh)[1]
    assert el-lo>=0 and ql-A*lo>=0 and (el-lo)*(ql-A*lo)>=bmax*bmax
    # Upper via sign/determinant or obvious first-diagonal Rayleigh if bmin=0.
    assert hi>=eh or (eh-hi)*(qh-A*hi)<=bmin*bmin
    return lo,hi

def trial_from_intervals(E0,A,B0,Q0,eps):
    el,eh=map(F,E0);bl,bh=map(F,B0);ql,qh=map(F,Q0);eps=F(eps)
    assert el<=eh and bl<=bh and ql<=qh
    A=F(A);assert A>=0
    if A==0:
        assert bl<=0<=bh and ql<=0<=qh
        return eh
    return rayleigh(eh,A,bh if eps>=0 else bl,qh,eps)

def optimum_eps_interval(E,A,B,Q):
    E,A,B,Q=map(F,(E,A,B,Q))
    if A==0:
        assert B==Q==0
        return None
    if B==0:return None # select seed or pure v depending Q/A versus E
    lo,hi=lower_upper(E,A,B,Q)
    a,b=(lo-E)/B,(hi-E)/B
    return min(a,b),max(a,b)

def signature_shift(q,delta):
    assert len(q)==len(delta)
    return tuple(a+b for a,b in zip(q,delta))
def signature_can_couple(A,B,allowed):
    """Necessary charge condition for ⟨a|operator|b⟩; not sufficiency."""
    A=set(map(tuple,A));B=set(map(tuple,B));allowed=tuple(map(tuple,allowed))
    return any(signature_shift(b,d) in A for b in B for d in allowed)

def product_signatures(components,zero):
    out={tuple(zero)}
    for possible in components:
        possible=tuple(map(tuple,possible))
        out={signature_shift(a,b) for a in out for b in possible}
    return out

def selftest():
    E,A,B,Q=center([[1,F(1,2)],[F(1,2),F(5,4)]],[[F(-1),F(3,2)],[F(3,2),F(-1,4)]])
    assert (E,A,B,Q)==(F(-1),F(1),F(2),F(-2))
    # Equivalent exact centered and original nonorthogonal Rayleigh at t=-1/4.
    eps=F(-1,4);alpha=1-eps*F(1,2);num=-alpha*alpha+3*alpha*eps-F(1,4)*eps*eps;den=alpha*alpha+alpha*eps+F(5,4)*eps*eps
    assert num/den==rayleigh(E,A,B,Q,eps)
    lo,hi=bracket([F(-11,10),F(-9,10)],A,[F(19,10),F(21,10)],[F(-21,10),F(-19,10)])
    a,b=lower_upper(E,A,B,Q);assert lo<=a<=b<=hi
    assert trial_from_intervals([F(-11,10),F(-9,10)],A,[F(19,10),F(21,10)],[F(-21,10),F(-19,10)],eps)>=rayleigh(E,A,B,Q,eps)
    assert center([[1,1],[1,1]],[[2,2],[2,2]])==(F(2),F(0),F(0),F(0))
    # Triangle, path and neutral signature conditions.
    a=(1,-1,0);b=(0,1,-1);c=(1,0,-1);zero=(0,0,0)
    assert not signature_can_couple([a],[b],[zero])
    assert not signature_can_couple([a],[b],[a,b])
    assert signature_can_couple([c],[b],[a])
    assert signature_can_couple([a],[a],[zero])
    assert product_signatures([[a,tuple(-x for x in a)],[b]],zero)=={c,(-1,2,-1)}
    assert signature_can_couple([(4,)],[(0,),(1,)],iter([(3,)]))
    assert product_signatures([iter([(1,),(2,)]),iter([(3,),(4,)])],(0,))=={(4,),(5,),(6,)}
    assert trial_from_intervals([1,2],0,[-1,1],[-2,2],F(1,2))==2
    try:rayleigh(1,0,1,1,2)
    except AssertionError:pass
    else:raise AssertionError("invalid null direction accepted")
    print("all generic centered/interval/charge controls PASS")
if __name__=='__main__':selftest()
