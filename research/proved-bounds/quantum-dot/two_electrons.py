"""Proved two-sided energies of two electrons in a 2D harmonic trap.  See README.md for the proof.

H = sum_i (-lap_i / 2 + w^2 r_i^2 / 2) + 1/r12 = (centre of mass, energy w) + (-lap + w^2 r^2/4 + 1/r).
f = exp(-w r^2/4) P(r) solves the relative problem at energy w + e when P = sum a_k r^k with a_0 = 1 and
(k+1)^2 a_{k+1} = a_k + (w (k-1) - e) a_{k-1}.  f > 0 on r > 0 proves E0 >= 2 w + e (Barta);
f(r) < 0 somewhere proves E0 < 2 w + e (cut at the first node, use as a trial state).
All arithmetic is on integers with outward rounding.  usage: python3 two_electrons.py w [digits]
"""
import sys
from fractions import Fraction as Fr
from math import isqrt

B = 400                      # binary places (more for weak traps, see main)
ONE = 1 << B
N = 800                      # terms kept


class V:                     # interval [lo, hi] / 2^B
    __slots__ = ("lo", "hi")

    def __init__(s, lo, hi):
        s.lo, s.hi = lo, hi

    @staticmethod
    def of(x):
        x = Fr(x) * ONE
        return V(x.numerator // x.denominator, -((-x.numerator) // x.denominator))

    def __add__(s, o): return V(s.lo + o.lo, s.hi + o.hi)
    def __sub__(s, o): return V(s.lo - o.hi, s.hi - o.lo)

    def __mul__(s, o):
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return V(min(p) >> B, -((-max(p)) >> B))

    def over(s, n): return V(s.lo // n, -((-s.hi) // n))     # n a positive integer


def series(w, e, R):
    """b_k = a_k R^k for k <= N, and a bound t on the sum of k |b_k| over the dropped terms.
    Below, x = r / R runs over (0, 1] and P = sum b_k x^k."""
    ww, ee, r1 = V.of(w * R * R), V.of(e * R * R), V.of(R)
    a = [V(ONE, ONE), r1]
    for k in range(1, N):
        a.append((r1 * a[k] + (ww * V.of(k - 1) - ee) * a[k - 1]).over((k + 1) ** 2))
    # c_k = k |b_k| obeys c_{k+1} <= q max(c_k, c_{k-1}) for k >= N, with q decreasing in k
    q = R / N + (w * N + abs(e)) * R * R / (N * (N - 1))
    assert q < Fr(1, 4), "too few terms for this radius"
    m = max(Fr(max(abs(x.lo), abs(x.hi)), ONE) * k for k, x in ((N, a[N]), (N - 1, a[N - 1])))
    return a, V.of(4 * q * m)                # q + q + q^2 + q^2 + ... <= 2 q / (1 - q) <= 4 q


def value(p, r):
    s, r = V(0, 0), V.of(r)
    for x in reversed(p):
        s = s * r + x
    return s


def slope(p, r):
    return value([V(x.lo * k, x.hi * k) for k, x in enumerate(p)][1:], r)


def moved(p, c):             # coefficients of p(r + c), by repeated synthetic division
    p, c = p[:], V.of(c)
    for i in range(len(p) - 1):
        for j in range(len(p) - 2, i - 1, -1):
            y = p[j + 1]
            p[j] = p[j] + c * y
    return p


def positive(w, e, R):
    """f > 0 on (0, R], f'(R) > 0, and the potential exceeds the energy from R on: then f'' + f'/r > 0
    keeps f rising for ever, so f > 0 everywhere."""
    a, t = series(w, e, R)
    pot = w * w * R * R / 4 + 1 / R
    if not (pot > w + e and w * w * R / 2 > 1 / R**2):
        return False
    f, df = value(a, 1), slope(a, 1)        # df = R P'(R)
    if (f - t).lo <= 0 or (df - t - V.of(w * R * R / 2) * (f + t)).lo <= 0:
        return False
    at, step, p = Fr(0), Fr(1, 32), a
    while at < 1:
        s, low, power = V.of(step), p[0] - t, V(ONE, ONE)
        for x in p[1:]:
            power = power * s
            if x.lo < 0:
                low = low + V(x.lo, x.lo) * power
        if low.lo > 0:
            at += step
            p = moved(p, step)
            step = min(2 * step, Fr(1, 8))
        else:
            step /= 2
            if step < Fr(1, 2**40):
                return False
    return True


def negative(w, e, R):
    a, t = series(w, e, R)
    return (value(a, 1) + t).hi < 0


def solve(w, digits):
    w = Fr(w)
    # A radius where the wrong solution has grown past 10^digits: w R^2 / 2 ~ 2.3 digits + margin
    R = Fr(isqrt(int(64 * (4.7 * digits + (24 if w > Fr(1, 50) else 50)) / w)) + 1, 8)

    def node(e):             # a guide only; both answers are proved again below
        a, _ = series(w, e, R)
        return value(a, 1).hi < 0

    lo, hi = Fr(0), w / 2
    while not node(hi):
        lo, hi = hi, hi + w / 2              # the levels are further apart than this
    grid = 10 ** (digits + 3)
    while hi - lo > Fr(4, grid):
        mid = Fr(int((lo + hi) / 2 * grid), grid)
        if node(mid): hi = mid
        else: lo = mid
    unit = Fr(1, 10**digits)
    low = (2 * w + lo) // unit * unit        # rounded down
    high = low + 2 * unit
    return low, high, positive(w, low - 2 * w, R), negative(w, high - 2 * w, R), R


if __name__ == "__main__":
    if Fr(sys.argv[1]) < Fr(1, 50):
        B, ONE, N = 1000, 1 << 1000, 1200
    digits = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    low, high, a, b, R = solve(sys.argv[1], digits)
    show = lambda x: f"{int(x * 10**digits) / 10**digits:.{digits}f}"
    print(f"w {sys.argv[1]}: {show(low)} <= E0 <= {show(high)}   lower proved: {a}  upper proved: {b}   (R = {float(R)})")
    sys.exit(not (a and b))
