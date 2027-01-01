"""Exact checks of constants and local tests. No integration or formal proof here."""
from fractions import Fraction as F
from math import factorial
from itertools import product


def check():
    assert __debug__
    # Triangular metric on the integer grid. Outside the box q >= 9/2.
    shells = [m*m + m*n + n*n for m,n in product(range(-2,3), repeat=2)]
    assert shells.count(1) == 6 and 2 not in shells and shells.count(3) == 6
    # exp(11) < 10^5, exp(11)>10. Bound the tail using ratios.
    partial = sum(F(11**k, factorial(k)) for k in range(41))
    assert 10 < partial < partial + F(11**41, factorial(41))/(1-F(11,42)) < 10**5
    q = F(1,10)
    assert 16*(3/(1-q)+q/(1-q)**2) < 64
    # Upper envelope as a multiple of epsilon^2 for every epsilon <= .001.
    ep = F(1,1000)
    S = F(4,100)+2*F(64,100**2)
    assert S < F(6,100) and 2*S < 1
    assert 4*S*ep < F(1,100)
    # All u outside the selected first shell are <1/2 and sum to <= 4S*ep^2.
    assert 5*(1+ep)+4*S*ep**2 < 6-ep**2/100
    assert 7*(1-ep) > 6+(F(64,100**2)+F(1,100))*ep**2
    print("Shell test: exactly 6, residual coefficient <=", S)
    # cos(x)>=1-x^2/2. These are strict for the worst allowed epsilon.
    pi_upper = F(22,7)
    assert 2*(1-(pi_upper/6)**2/2) > F(3,2)
    assert 1-(pi_upper/6+10*ep)**2/2 > F(4,5)
    assert ((1+ep)/F(4,5))**2 < 2
    assert (1+ep)*(F(1,2)+20*ep) < 1-ep
    assert (1+2*(1+ep)/(1-ep))**2 < 10
    assert F(12,10)**2 < 2
    print("Geometry: angular, active facet, circumradius and packing margins pass")
    # Worst allowed t-selection coefficient 2 a sqrt(pi) sum_{j=1}^3 1/sqrt(j).
    assert F(1732,1000)**2 < 3 and F(108,100)**2 * F(1732,1000) > 2
    assert F(178,100)**2 > pi_upper and 2*F(71,100)**2 > 1 and 3*F(58,100)**2 > 1
    assert 2*F(108,100)*F(178,100)*(1+F(71,100)+F(58,100)) < 10
    assert F(1,2) < 6*(4*(1-ep)**2-2)/7
    # A distortion with singular values in [.99,1.01] preserves spacing >1.
    assert 2*F(99,100)**2 > F(1733,1000) and F(1733,1000)**2 > 3
    # Ewald Hessian shell bound including .99 distortion and a>=1.07.
    assert F(107,100)**2*F(1733,1000) < 2
    z = pi_upper**2*(2/(F(1732,1000)*F(99,100)*F(107,100)))**3
    assert F(1772,1000)**2 < F(3141,1000)
    assert z < 16 and 12/F(1772,1000)+16/(16*F(8,10)**3) < 9
    print("Scale averaging, divergence and localized orbital margins pass")
    # Exhaust all subsets on a small rational PSD model with nonnegative slack.
    # The matrix need not be a physical Ewald kernel.
    cases = 0
    for v in product((F(-1,5),F(0),F(1,4)),repeat=4):
        for e in (F(0),F(1,10)):
            # H=vv^T, P_i=e+i/80, a=1.
            p = [e+F(i,80) for i in range(4)]
            y = [1 + p[i] + v[i]*sum(v) for i in range(4)]
            L = sum(y)-4
            for mask in range(16):
                I = [i for i in range(4) if mask >> i & 1]
                X = sum(1+y[i] for i in I)
                assert sum(v[i] for i in I)**2 <= X
                dev = abs(sum(y[i]-1 for i in I))
                assert max(dev-L,0)**2 <= L*X
                assert X <= 4*len(I)+3*L
                cases += 1
    print("Exact PSD model subset checks:", cases)


if __name__ == "__main__":
    check()
