"""Recheck higher coefficients with ordinary monomials and sphere moments."""
from fractions import Fraction as F
from itertools import product
from math import factorial as fac, comb, prod

from response import solve
from audit_response import integral, multiply, transpose
from higher import projected_norm2, coefficients


def angular():
    # Eight times the solid Legendre harmonic of degree four at y-x.
    poly = {(4,0,0):3, (0,4,0):3, (0,0,4):8,
            (2,2,0):6, (2,0,2):-24, (0,2,2):-24}
    parts = {1:[], 2:[], 3:[]}
    for powers, a in poly.items():
        for x in product(*(range(k+1) for k in powers)):
            if sum(x) in parts:
                y = tuple(k-j for k,j in zip(powers,x))
                f = a*(-1)**sum(x)*prod(comb(k,j) for k,j in zip(powers,x))
                parts[sum(x)].append((x,y,f))

    def moment(x,y):
        p = [u+v for u,v in zip(x,y)]
        if any(k%2 for k in p):
            return 0
        return F(prod(prod(range(1,k,2)) for k in p), prod(range(1,sum(p)+2,2)))
    return {l:sum(a*b*moment(x,u)*moment(y,v)
                  for x,y,a in terms for u,v,b in terms)/64
            for l,terms in parts.items()}


def direct_norm(n,z,scale):
    # Unnormalized polynomial in x=2r,y=2s. Integrate out y, then square.
    A = [[(-1)**j*comb(i+3,i-j)*(fac(n)//fac(j)) if j<=i else 0
          for j in range(n)] for i in range(n)]
    p = multiply(multiply(transpose(A), [z[i:i+n] for i in range(0,n*n,n)]), A)
    q = [sum(fac(j+4)*x for j,x in enumerate(row)) for row in p]
    return F(sum(a*b*fac(i+j+4) for i,a in enumerate(q) for j,b in enumerate(q)),
             24**3 * (scale*fac(n)**2)**2)


def audit(n):
    w = angular()
    assert w == {1:F(4,3), 2:F(14,5), 3:F(4,3)}
    c = solve(1,1,n)
    mu = direct_norm(n,*c)
    assert mu == projected_norm2(*c)
    a,b = integral(1,1,*c)
    # No square roots. Compare squared error margins using the triangle inequality.
    delta2 = F(2,9)*(b-a)
    assert mu > delta2 > 0
    (lo,hi),pair = coefficients(n)
    for margin in (mu+delta2-lo/36, hi/36-mu-delta2):
        assert margin > 0 and margin**2 >= 4*mu*delta2
    q = integral(1,3,*solve(1,3,n))
    p = integral(2,2,*solve(2,2,n))
    assert pair == tuple((w[1]+w[3])*i/2 + w[2]*j/2 for i,j in zip(q,p))
    print("Both brackets checked by monomial integration")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit(32)
