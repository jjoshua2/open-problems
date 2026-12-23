"""Exact ground-state energy of two electrons in a two-dimensional harmonic dot, by two independent methods.

H = sum_i (-1/2 lap_i + 1/2 w^2 r_i^2) + 1/|r_1 - r_2|, effective atomic units.

The centre of mass separates and contributes w. The relative motion in the singlet ground state (angular momentum 0) obeys
    -phi'' - phi'/r + (w^2 r^2 / 4 + 1/r) phi = eps phi,        E = w + eps.
Method 1: power series for phi in 60-digit arithmetic. eps is the value for which phi vanishes at a radius where exp(-w r^2/4) is
negligible. Method 2: spectral elements in double precision, a generalized eigenvalue problem with no input from method 1 or from
the literature.

Checks: w = 1 and w = 1/6 have the closed forms E = 3 and E = 2/3.
Usage: python3 two_electron_dots.py        (needs numpy, scipy and mpmath; runs in under a minute)
"""
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.linalg import eigh

DIGITS = 60
FREQUENCIES = ['1', '0.5', '0.28', '0.25', '1/6', '0.1', '1/36', '1/64', '0.01']


def series_energy(w, start):
    """eps from the power series, starting from a double-precision estimate."""
    radius = mp.sqrt(4 * mp.mpf(DIGITS) * mp.log(10) / w / mp.mpf('1.3'))

    def phi(eps):
        a = [mp.mpf(1), mp.mpf(1)]
        total, power, k = a[0] + a[1] * radius, radius, 0
        tiny = mp.mpf(10)**(-DIGITS)
        while True:
            a.append((a[k + 1] - eps * a[k] + (w * w / 4 * a[k - 2] if k >= 2 else 0)) / mp.mpf((k + 2)**2))
            last = abs(a[k + 1] * power)
            power *= radius
            total += a[k + 2] * power
            k += 1
            if k > 50 and max(abs(a[k + 1] * power), last) < tiny * max(1, abs(total)):
                return total
            if k > 20000:
                raise RuntimeError('the series did not converge')

    return mp.findroot(phi, (start * (1 - 1e-9), start * (1 + 1e-9)), solver='secant', tol=mp.mpf(10)**(-DIGITS // 2), verify=False)


def element_energy(w, elements=40, order=12):
    """eps from continuous piecewise polynomials on [0, R] with Gauss quadrature."""
    end = np.sqrt(160 / w)
    x, weight = leggauss(order + 4)
    nodes = np.concatenate([[-1], np.sort(Legendre.basis(order).deriv().roots().real), [1]])
    coefficients = np.linalg.inv(np.vander(nodes, order + 1, increasing=True))
    value = np.vander(x, order + 1, increasing=True) @ coefficients
    powers = np.zeros((len(x), order + 1))
    for k in range(1, order + 1):
        powers[:, k] = k * x**(k - 1)
    slope = powers @ coefficients
    edges = np.linspace(0, 1, elements + 1)**1.5 * end
    size = elements * order + 1
    h, s = np.zeros((size, size)), np.zeros((size, size))
    for e in range(elements):
        half = (edges[e + 1] - edges[e]) / 2
        r = edges[e] + half * (x + 1)
        dr = weight * half
        block = slice(e * order, (e + 1) * order + 1)
        h[block, block] += (slope.T * (dr * r / half**2)) @ slope + (value.T * (dr * (w * w * r**3 / 4 + 1))) @ value
        s[block, block] += (value.T * (dr * r)) @ value
    return eigh(h[:-1, :-1], s[:-1, :-1], eigvals_only=True, subset_by_index=[0, 0])[0]  # phi(R) = 0


if __name__ == '__main__':
    mp.mp.dps = DIGITS
    print('%-6s %-22s %-16s' % ('w', 'E, power series', 'E, elements'))
    for name in FREQUENCIES:
        top, _, bottom = name.partition('/')
        w = mp.mpf(top) / mp.mpf(bottom or 1)
        rough = element_energy(float(w))
        print('%-6s %-22s %.12f' % (name, mp.nstr(w + series_energy(w, mp.mpf(rough)), 18), float(w) + rough))
