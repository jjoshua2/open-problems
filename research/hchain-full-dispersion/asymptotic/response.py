"""Exact enclosures for isolated H-H angular response coefficients."""
from fractions import Fraction as F
from math import factorial
from decimal import Decimal, localcontext


def solve(l, m, n):
    # Coordinates in L_i^(2l+1)(2r) L_j^(2m+1)(2s).
    # Solve rs H c = rs, with H the two-atom shifted hydrogen operator
    # restricted to fixed angular momenta after factoring phi*solid harmonic.
    def d(k, i):
        return factorial(i+2*k+1)//factorial(i)
    def times_r(k, i):
        # coefficients of twice the radial multiplier
        return [(i, 2*(i+k+1)), (i+1, -i-1), (i-1, -i-2*k-1)]
    rows = range(n*n)
    b = [0]*(n*n)
    for i, a in times_r(l, 0)[:2]:
        for j, c in times_r(m, 0)[:2]:
            b[i*n+j] = a*c
    diag, wt, edges = [], [], []
    for v in rows:
        i, j = divmod(v, n)
        wt.append(d(l,i)*d(m,j))
        # coefficients of 4rs H
        diag.append(4*((j+m)*(i+l+1)+(i+l)*(j+m+1)))
        off = []
        for a, f in times_r(l, i)[1:]:
            if 0 <= a < n:
                off.append((a*n+j, 2*(j+m)*f))
        for a, f in times_r(m, j)[1:]:
            if 0 <= a < n:
                off.append((i*n+a, 2*(i+l)*f))
        edges.append(off)
    incoming = [[] for _ in rows]
    for i in rows:
        for j, a in edges[i]:
            incoming[j].append((i, a))
    edges = incoming
    # Search only. The proof does not require convergence.
    with localcontext() as ctx:
        ctx.prec = 52
        def dot(x, y):
            return sum(x[i]*y[i]*wt[i] for i in rows)
        x = [Decimal(0)]*len(rows)
        r = list(map(Decimal, b))
        p = [r[i]/diag[i] for i in rows]
        rho = dot(r, p)
        for _ in range(6*n):
            y = [diag[i]*p[i] + sum(a*p[j] for j,a in edges[i]) for i in rows]
            step = rho/dot(p,y)
            for i in rows:
                x[i] += step*p[i]
                r[i] -= step*y[i]
            z = [r[i]/diag[i] for i in rows]
            new = dot(r,z)
            if new < Decimal('1e-56'):
                break
            beta = new/rho
            p = [z[i]+beta*p[i] for i in rows]
            rho = new
        scale = 10**35
        return [round(a*scale) for a in x], scale


def check(l, m, x, scale):
    # Reconstruct the full residual, retaining the outside shell.
    from math import isqrt
    n = isqrt(len(x))
    assert n*n == len(x) and scale > 0
    r = [[0]*(n+1) for _ in range(n+1)]
    def d(k,i):
        return factorial(i+2*k+1)//factorial(i)
    def tails(k):
        a = [d(k,i) for i in range(n+1)]
        return [a[0]] + [b-a0 for a0,b in zip(a,a[1:])]
    source = [[4*(l+1)*(m+1), -2*(l+1)], [-2*(m+1), 1]]
    for i in range(2):
        for j in range(2):
            r[i][j] = scale*source[i][j]
    for k, z in enumerate(x):
        i,j = divmod(k,n)
        r[i][j] -= 4*z*((j+m)*(i+l+1)+(i+l)*(j+m+1))
        r[i+1][j] += 2*z*(j+m)*(i+1)
        r[i][j+1] += 2*z*(i+l)*(j+1)
        if i:
            r[i-1][j] += 2*z*(j+m)*(i+2*l+1)
        if j:
            r[i][j-1] += 2*z*(i+l)*(j+2*m+1)
    value = 0
    for k, z in enumerate(x):
        i,j = divmod(k,n)
        y = source[i][j]*scale if i<2 and j<2 else 0
        value += z*(y+r[i][j])*d(l,i)*d(m,j)
    # Residual norm via two suffix sums of the Laguerre coefficients.
    for i in reversed(range(n)):
        for j in range(n+1):
            r[i][j] += r[i+1][j]
    for j in reversed(range(n)):
        for i in range(n+1):
            r[i][j] += r[i][j+1]
    u,v = tails(l), tails(m)
    square = sum(z*z*u[i]*v[j] for i,row in enumerate(r) for j,z in enumerate(row))
    angular = F(2,3) if (l,m)==(1,1) else F(2)
    scale2 = 4*scale**2*2**(2*l+2*m)
    low = angular*value/scale2
    error = angular*square/(scale2*(2*l+1)*(2*m+1))
    return low, low+F(4,3)*error


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    den = 10**20
    brackets = {
        1: (649902670540583931093, 649902670540583990861),
        2: (12439908358362234360366, 12439908358362234481158),
    }
    for m in (1, 2):
        low, high = check(1, m, *solve(1, m, 32))
        a, b = brackets[m]
        assert 0 < F(a, den) <= low <= high <= F(b, den)
        print(f"a{4+2*m} in [{a}, {b}] / 10^20")
    # Finite positive sum gives a rigorous lower bound on zeta(6).
    z = sum(F(1, i**6) for i in range(1, 1001))
    assert z * F(brackets[1][0], den) > F(6611739728396, 10**12)
    print("a6*zeta(6) > 6.611739728396")
