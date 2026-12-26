"""Cross-check both isolated response brackets by direct monomial integration."""
from fractions import Fraction as F
from math import factorial as fac, comb, isqrt
from response import solve, check


def transpose(a):
    return list(zip(*a))


def multiply(a,b):
    cols = transpose(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def integral(l,m,coeff,scale):
    # Variables x,y are twice the radii. Include the x^-1 and y^-1 slots.
    n = isqrt(len(coeff))
    assert n*n == len(coeff)
    def basis(k):
        return [[0]+[(-1)**j*comb(i+2*k+1,i-j)*(fac(n)//fac(j)) if j<=i else 0
                     for j in range(n)] for i in range(n)]
    z = multiply(multiply(transpose(basis(l)),[coeff[i:i+n] for i in range(0,n*n,n)]),basis(m))
    scale *= fac(n)**2
    g = [[0]*(n+1) for _ in range(n+1)]
    g[1][1] = scale
    # After factoring out the ground orbital and degree l solid harmonic
    # K_l x^a = 2(a+l)x^(a-1) - 2a(a+2l+1)x^(a-2).
    for a in range(n):
        for b in range(n):
            v = 2*z[a+1][b+1]
            g[a][b+1] -= (a+l)*v
            g[a+1][b] -= (b+m)*v
            if a:
                g[a-1][b+1] += a*(a+2*l+1)*v
            if b:
                g[a+1][b-1] += b*(b+2*m+1)*v
    def moment(k):
        return [[fac(2*k+i+j) for i in range(n+1)] for j in range(n+1)]
    h = multiply(multiply(moment(l),g),moment(m))
    def dot(a,b):
        return sum(x*y for row,col in zip(a,b) for x,y in zip(row,col))
    angular = F(6,9) if m==1 else 2*9*F(1,3)*(F(2,15)+F(1,5))
    f = angular / (2**(2*l+2*m+2)*scale**2)
    low = f*(scale*multiply(multiply(moment(l),z),moment(m))[1][1]+dot(z,h))
    return low, low+F(4,3)*f*dot(g,h)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    for m in [1,2]:
        args = (1,m,*solve(1,m,32))
        result = integral(*args)
        assert result == check(*args)
        print("Both exact endpoints agree for angular channel",1,m)
