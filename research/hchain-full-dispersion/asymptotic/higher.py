"""Exact checks of isolated response brackets for the R^-9 and R^-10 terms."""
from fractions import Fraction as F
from math import factorial, isqrt

from response import check, solve


def projected_norm2(coeff, scale):
    # q is partial contraction with the normalized dipole on the second site.
    n = isqrt(len(coeff))
    assert n*n == len(coeff) and n >= 2
    q = [coeff[n*i]-coeff[n*i+1] for i in range(n)]
    total = 0
    for i, a in enumerate(q):
        # Laguerre Gram matrix in (4/3) r^4 exp(-2r) dr.
        d = factorial(i+3)//factorial(i)
        total += d*2*(i+2)*a*a
        if i:
            total -= 2*d*i*a*q[i-1]
    return F(total, 24*scale**2)


def sqrt_upper(x):
    return F(1+isqrt((x*10**48)//1), 10**24)


def coefficients(n):
    c = solve(1, 1, n)
    a, b = check(1, 1, *c)
    # check returns the variational form and gap-corrected form.
    # A single Cartesian dipole product has 1/6 the squared angular mean.
    delta = sqrt_upper((b-a)*F(2, 9))
    norm = projected_norm2(*c)
    error = 36*delta*(2*sqrt_upper(norm)+delta)
    # check uses angular factor 2 for every channel except (1,1).
    lo13, hi13 = check(1, 3, *solve(1, 3, n))
    lo22, hi22 = check(2, 2, *solve(2, 2, n))
    return ((36*norm-error, 36*norm+error),
            (F(4, 3)*lo13+F(7, 5)*lo22, F(4, 3)*hi13+F(7, 5)*hi22))


def lattice(n=256):
    scale = 10**24
    a = sum(scale//(i*j*(i+j))**3 for i in range(1, n+1) for j in range(1, n+1))
    return F(a,scale), F(a+n*n,scale)+F(1,2*n**5)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    c, d = coefficients(32)
    t = lattice()
    for name, (lo, hi), a, b in [
        ('b9', c, '43.2849281', '43.2849300'),
        ('a10', d, '3285.82841496742169', '3285.82841496742171'),
        ('tau', t, '0.1361509247534', '0.1361509247539'),
        ('b9 * tau', (t[0]*c[0], t[1]*c[1]), '5.89328298', '5.89328325')
    ]:
        assert 0 < F(a) <= lo <= hi <= F(b)
        print(f'{name} in [{a}, {b}]')
