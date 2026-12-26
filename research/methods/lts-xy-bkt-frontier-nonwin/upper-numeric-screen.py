"""Bounds on the square-lattice XY transition temperature.

Adapted from Part I of 0thomas, pull request #352652 (Apache-2.0).
This revision uses a positive definite diagonal weight with a factorial
tail. It uses affine rates and counts attachments in two triangles in series.
Part II adapts the tensor-train strip comparison of 0thomas, #352652
at 4b44ec39, with new parameters for the strip certificate.
It builds on detochenko (#314618, 566080d4), treybeathard-jpg (#302858,
d633dd25) and nikcron-1 (#270384), under Apache-2.0.
See README.md for the method and all sources.
"""
import gc
import sys
import time
import json
import math
import os
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


# Exact pivotal comparisons.
BETA = F(1000000, 570323)
AUX = F(29, 5)
CUTOFF = 46
GRID = 10**166


def need(test, message):
    if not test:
        raise ArithmeticError(str(message))


class Box:
    """Closed interval [lo/GRID, hi/GRID] with directed rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        need(lo <= hi, "empty interval")
        self.lo, self.hi = lo, hi

    def __add__(a, b):
        return Box(a.lo + b.lo, a.hi + b.hi)

    def __sub__(a, b):
        return Box(a.lo - b.hi, a.hi - b.lo)

    def __mul__(a, b):
        if a.lo >= 0 and b.lo >= 0:
            return Box(a.lo * b.lo // GRID, -(-a.hi * b.hi // GRID))
        t = a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi
        return Box(min(t) // GRID, -(-max(t) // GRID))

    def __truediv__(a, b):
        need(b.lo > 0, "nonpositive denominator")
        return Box(
            a.lo * GRID // (b.hi if a.lo >= 0 else b.lo),
            -(-a.hi * GRID // (b.lo if a.hi >= 0 else b.hi)),
        )


def rat(n, d=1):
    f = F(n, d) * GRID
    return Box(f.numerator // f.denominator, -(-f.numerator // f.denominator))


def lower(*xs):
    return Box(min(x.lo for x in xs), min(x.hi for x in xs))


def upper(*xs):
    return Box(max(x.lo for x in xs), max(x.hi for x in xs))


def not_less(a, b, label):
    need(a.lo >= b.hi, label)


ZERO, ONE, TWO = rat(0), rat(1), rat(2)
EPS, RETAIN = rat(1, 20), rat(3, 4)
KFREE, CFREE = rat(950, 1000), rat(412, 1000)
POS4, NEG4, LINK3 = rat(63, 1000), rat(15, 1000), rat(4, 5)


def bessel(arg):
    # rho_n = arg / (2(n+1) + arg*rho_(n+1)).  Start with 0 <= rho_100 <= 1.
    x = rat(arg)
    ratios = [None] * 100 + [Box(0, GRID)]
    for i in reversed(range(100)):
        ratios[i] = x / (rat(2 * i + 2) + x * ratios[i + 1])
    weight = [ONE]
    for v in ratios[: 2 * CUTOFF + 3]:
        weight.append(weight[-1] * v)
    return ratios, weight


R, U = bessel(BETA)
# Positive definite diagonal weight. The first eight consecutive
# ratios are rational. The rest have a scaled factorial tail.
A = F(57, 20)
tau = [F(j, 10**8) for j in (
    87950000, 70500000, 60740971, 54490941, 48884506, 43855342, 39343963, 35297021
)] + [A / (j+1) for j in range(8, 101)]
T = [rat(q) for q in tau]
V = [ONE]
for q in T:
    V.append(V[-1] * q)


def check_diagonal():
    # Complete the analytic comparisons down to the start of the tail.
    need(tau[1] >= tau[0]**3, "curvature at the origin")
    for j in range(10):
        need(0 < tau[j] < 1, "diagonal range")
        not_less(T[j], R[j], "lower ratio")
        not_less(rat(AUX / BETA) * R[j], T[j], "upper ratio")
        if j:
            need(tau[j-1]*j/(j+1) <= tau[j] < tau[j-1], "ratio step")
        if j >= 2:
            need(tau[j]*tau[j-2] >= tau[j-1]**2, "curvature")
    need(2*A >= BETA and 2*A*(1 + BETA**2 / (4*9*10)) <= AUX, "tail ratios")

    # Exact Bernstein coefficients of the Fourier polynomial less
    # the absolute bound for all omitted terms. The variable is
    # (1+cos(theta))/2.
    n = 22
    w = [F(1)]
    for q in tau[:n+1]:
        w.append(w[-1] * q)
    tail = 2*w[n+1] / (1 - tau[n+1])
    coeff = [F(1)-tail for _ in range(n+1)]
    C = math.comb
    for j in range(1, n+1):
        for i in range(j+1):
            a = 2*w[j]*(-1)**(j-i)*C(2*j, 2*i)
            for k in range(i, i+n-j+1):
                coeff[k] += a*C(n-j, k-i)/C(n, k)

    need(min(coeff) > F(1, 10000), "Bernstein lower bound")
r, s = R[0], T[0]
f, g = r * r, r * s
# Unnormalised cell weight derivatives. The h=0 gain is shared by the two ends.
delta = (f + g - ONE) / TWO
loss_base = g * (ONE - U[2]) - f
p_full = R[2] * T[2]
split = rat(17, 100)
shift = split * (p_full - (ONE - r / T[1]))
p_two = p_full - shift
move = rat(17, 20)
reward_base = move * U[4] * V[4]
extra_base = g * r * (T[1] - R[1])
gain = U[2] * V[2] * (p_two - (ONE - r / T[1]))
# These coefficients use half of a side derivative. If there is just
# one possible target, the finite checks can use twice this amount.
paid_closed, paid_open = f / TWO, g * U[2] / TWO


@lru_cache(None)
def reflected(h):
    """x_i is for the edge opposite i. Site order is corner, end, end."""
    m = tuple(-v if v <= 0 else v - 1 for v in h)
    x = []
    for i, w in enumerate((V, U, U)):
        a, b = m[i - 1], m[(i + 1) % 3]
        x.append(w[a + b + 1] / w[abs(a - b)])
    return tuple(x)


@lru_cache(None)
def all_nonpositive(h):
    # Order is empty, the three pairs indexed by the omitted vertex, all.
    need(max(h) <= 0, "signs")
    x = reflected(h)
    b = tuple(x[i - 1] * x[(i + 1) % 3] for i in range(3))
    d = lower(*b)
    return (d, *(upper(ZERO, y - d) for y in b), ONE - sum(b, ZERO) + TWO * d)


def original(h, i):
    x = reflected(h)
    return upper(ZERO, ONE - x[i] / upper(x[i - 1], x[(i + 1) % 3]))


@lru_cache(None)
def mixed(h):
    """Values that bound the probabilities and the item 4 slope."""
    need(sum(v > 0 for v in h) == 1, "mixed signs")
    i = next(i for i, v in enumerate(h) if v > 0)
    q = original(h, i)
    if min(h) == 0:
        if i != 0 and h[i] == 1:
            return q, U[2], ZERO
        if i != 0 and h[i] == 2:
            # Current value for the open status and a global upper bound.
            # The derivative is allocated in the target only.
            return q + progress * (p_two - q), p_two, ZERO
    elif h[i] == 1:
        bump = EPS * q * (ONE - q)
        return q, q + bump, bump
    elif h[i] == 2:
        first = h[:i] + (1,) + h[i + 1 :]
        q = upper(q, RETAIN * original(first, i))
    return q, q, ZERO


def first_checks():
    need(0 < BETA < AUX, "coupling order")
    for x in (D, loss, gain, extra, reward, cubic_pay, shift, move * p_full - shift):
        need(x.lo > 0, "wrong sign of interpolation")
    # Local comparison and the unbounded cases of the sign coupling.
    for a, b, label in [
        (T[1], r, "first end ratio"),
        (r, T[3], "third height"),
        (r, T[2], "second end ratio"),
        (U[2], p_two, "decreasing target"),
        (p_two, ONE - r / T[1], "gain"),
        (ONE - s * s, EPS, "boost budget"),
        (R[1], V[3], "odd product"),
        (TWO * R[1], T[1], "even product"),
        (rat(2, 3), T[2] * T[3], "product induction"),
        (R[2], T[11], "separated heights"),
        (T[2], R[2], "ratios"),
        (ONE, TWO * g - f + delta, "zero-cell mass"),
        (f, delta, "empty mass"),
    ]:
        not_less(a, b, label)
    need((s - r).lo > 0 and (ONE - s).lo > 0, "strict ratios")
    h0 = (0, 0, 0)
    law = list(all_nonpositive(h0))
    law[0] = law[0] - delta
    law[4] = law[4] + delta
    not_less(law[0] * law[4], law[2] * law[3], "zero-cell association")

    for h in [(-1, 0, 0), (0, -1, 0)]:
        not_less(law[0], all_nonpositive(h)[0], ("first monotone step", h))

    # Exactly one zero. For the other two magnitudes <= 11 evaluate the two
    # monotone envelopes, including all smaller nonpositive magnitudes.
    def envelope(i, j, m, n):
        def at(a):
            h = tuple(0 if k == i else -a if k == j else n for k in range(3))
            return mixed(h)[1]

        return upper(*(at(a) for a in range(m + 1)))

    for i, j in [(0, 1), (1, 0)]:
        for m, n in product(range(1, 12), repeat=2):
            q = envelope(i, j, m, n) + envelope(i, 3 - i - j, n, m)
            not_less(ONE, q, ("one zero", i, j, m, n))


def profile(i, a, b):
    """Data for a side cell. All entries use its weight at height 1 as unit."""

    def hh(v):
        return (v, a, b) if i == 0 else (a, v, b)

    w = U if i == 0 else V

    def weight(v):
        return U[abs(a - v)] * w[abs(b - v)]

    # At -2 the four entries are the two total masses, then the
    # two isolated masses. Keep the minimum empty mass in item 8.
    neg2 = weight(-2) / weight(1)
    if max(a, b) > 0:
        mx = ZERO if min(a, b) > 0 else upper(*mixed(hh(-2))[:2])
        cubic = (neg2, ZERO, neg2 * (ONE - mx), ZERO, ZERO, ZERO)
    else:
        row2 = all_nonpositive(hh(-2))
        base = row2[0] - (shift if i == 1 and a == b == 0 else ZERO)
        low = neg2 * base
        high = neg2 * row2[i + 1]
        touch = sum((row2[o + 1] for o in range(3) if o != i), ZERO)
        cubic = (low + neg2 * touch, high + neg2 * row2[4], low, high,
                 neg2 * touch, neg2 * row2[4])

    x, y = weight(0) / weight(1), weight(2) / weight(1)
    prev = weight(-1) / weight(1)
    if max(a, b) > 0:
        q3 = ZERO if min(a, b) > 0 else upper(*mixed(hh(-3))[:2])
        mass = weight(-3) / weight(1)
        isolated3 = mass * (ONE - q3)
        qneg = ZERO if min(a, b) > 0 else upper(*mixed(hh(-1))[:2])
        neg = (prev * (ONE - qneg), ZERO)
        q = ZERO if min(a, b) > 0 else upper(*mixed(hh(0))[:2])
        # F0 = x exactly for the only status. Using q maximal gives an
        # admissible lower bound in every increasing expression in isolation.
        iso, rest = x * (ONE - q), x * q
        return ((ONE, ZERO), (ONE, ZERO), ZERO, (y, ZERO),
                (iso, ZERO), (rest, ZERO), neg, (mass, isolated3, *cubic))

    row = all_nonpositive(hh(0))
    isolated = [x * row[0], x * row[i + 1]]
    if hh(0) in ((0, 0, -2), (0, -2, 0)):
        isolated[0] = x * (row[0] - shift)
    if a == b == 0:
        isolated[0] = x * (row[0] - delta)
    if hh(0) in ((0, 0, -3), (0, -3, 0)):
        isolated[0] = isolated[0] * (ONE - move)
    attached = [x * sum((row[left + 1] for left in range(3) if left != i), ZERO), x * row[-1]]
    # At (0,0,-1) the CE pair can move to ALL. Drop its mass for
    # lower bounds on both statuses. At (0,-1,0) use the other end.
    if hh(0) in ((0, 0, -1), (0, -1, 0)):
        omitted = 1 if b == -1 else 2
        if omitted == i:
            isolated[1] = ZERO
        else:
            attached[0] = x * sum(
                (row[left + 1] for left in range(3) if left not in (i, omitted)), ZERO
            )
    row_minus = all_nonpositive(hh(-1))
    neg = (prev * row_minus[0], prev * row_minus[i + 1])
    start, end, rate = mixed(hh(1))
    p_lo, p_hi = lower(start, end), upper(start, end)
    pl = (ONE - p_hi, p_lo)
    ph = (ONE - p_lo, p_hi)
    start, end, _ = mixed(hh(2))
    t = (y * (ONE - upper(start, end)), y * lower(start, end))
    return pl, ph, rate, t, tuple(isolated), tuple(attached), neg, (ZERO, ZERO, *cubic)


XMIN = rat(1850, 100)
AOPEN, SOPEN, BOPEN, NCURV = rat(945, 1000), rat(89, 100), rat(84, 100), rat(58, 100)


def enough(u, w, rhs):
    return rhs.hi <= 0 or (rat(4) * u * w).lo >= (rhs * rhs).hi


POS3, NEG3, ISO3 = rat(23, 100), rat(99, 1000), rat(69, 1000)


def support(u, w, rhs, b=ZERO, c=ZERO, h=ZERO, lo=ZERO):
    """Prove u*x + w/x + b*x^2 + c*x^3 + h*x^4 >= rhs for x>0, x>=lo."""
    if enough(u, w, rhs):
        return True
    if lo.lo and (u*lo + b*lo*lo + c*lo*lo*lo + h*lo*lo*lo*lo).lo >= rhs.hi:
        return True

    # Choose a tangent by bisection. No accuracy assumption on this choice.
    low, high = 0, 1 << 50
    scale = 1 << 32
    for _ in range(50):
        mid = (low + high) // 2
        slope = (u.lo * scale**3 + 2 * b.lo * mid * scale**2
                 + 3 * c.lo * mid**2 * scale + 4 * h.lo * mid**3)
        if slope * mid**2 < w.lo * scale**5:
            low = mid
        else:
            high = mid
    a = upper(lo, rat(high, scale))
    sq = a * a
    linear = u + TWO * b * a + rat(3) * c * sq + rat(4) * h * sq * a
    cost = rhs + b * sq + TWO * c * sq * a + rat(3) * h * sq * sq
    if enough(linear, w, cost):
        return True
    return (lo.lo > 0 and (linear * lo * lo).lo >= w.hi
            and (linear * lo + w / lo).lo >= cost.hi)


def free_tests(data, label):
    _, ph, rate, b, iso, rest, neg, deep = data
    for status, pay in [((0,), paid_closed), ((1,), paid_open), ((0, 1), ZERO)]:
        def add(v):
            return sum((v[k] for k in status), ZERO)

        u = D * add(iso)
        v = D * KFREE * add(rest)
        w = gain * CFREE * add(b)
        n = extra * KFREE * CFREE * add(neg)
        rhs = loss * add(ph) - rate * pay
        small = cubic_pay * ISO3 * add(deep[2:4])
        large = cubic_pay * add(deep[4:6])
        bonus = reward * deep[1] if 0 in status else ZERO
        need(support(u + v, w, rhs, n, small), ("small free", label, status))
        # For x >= 1, separate the fixed height 1 from the other cases.
        if label == (1, 0, 0) and status == (1,):
            # Both edges are necessary. For Y, I + R/2 >= (x + k)/2.
            u = u + D * rest[1] / TWO
            v = v / TWO
        improved = NCURV * (gain * add(b) + extra * KFREE * add(neg))
        need(support(u, w + n, rhs - v, ZERO, large * POS3, bonus * POS4, rat(9)),
             ("large free", label, status))
        need(support(u, improved, rhs - v, ZERO, large * POS3, bonus * POS4, ONE),
             ("large free", label, status))
        u = D * AOPEN * add(iso)
        w = BOPEN * NCURV * (gain * add(b) + extra * add(neg))
        base = loss * add(ph) - SOPEN * rate * pay
        need(support(u, w, base, ZERO, AOPEN * large * NEG3, LINK3 * bonus * NEG4, XMIN),
             ("negative", label, status))


def tail_checks():
    M = CUTOFF
    # Fixed positive side. Curvatures for steps at heights 1 and 0.
    not_less(rat(1, 2), f, "curvature floor")
    not_less(rat(M - 1, M) * f, CFREE, "free curvature")
    not_less(ONE - EPS, KFREE, "boost at height one")
    not_less((ONE - RETAIN) * R[1] / T[M] + RETAIN / TWO, ONE, "positive height two")
    not_less(ONE - RETAIN, KFREE * T[M - 1] * T[M] * T[M + 1] / U[3], "height two at minus one")
    # Cross-edge ratios when one magnitude is large.
    not_less(r / T[M], rat(9), "height one, large ratio")
    not_less(R[1], T[M - 1], "large to small")
    not_less(U[3], T[M - 2] * T[M - 1] * T[M], "large to medium")
    not_less(
        R[1] * R[2] * R[3], T[M - 3] * T[M - 2] * T[M - 1] * T[M] * T[M + 1], "large to medium 2"
    )
    not_less(U[5] / U[2], V[M+3] / V[M-4], "large to medium 3")
    not_less(R[3] * R[4] * R[5], V[9], "three ratios")
    not_less(rat(1, 2), T[9] * T[10], "induction")
    # Fixed nonpositive side with a magnitude at least M.
    for a, b in [
        (ONE - T[M] / r, SOPEN),
        (ONE - rat(AUX / BETA) * T[M - 1] * T[M + 1], SOPEN),
        (ONE - T[M] / R[1], BOPEN),
        (ONE - T[M - 1] * T[M] * T[M + 1] / U[3], BOPEN),
        (ONE - rat((AUX / BETA) ** 3) * T[M - 2] * T[M + 2], BOPEN),
        (ONE - T[M] * s, AOPEN),
        (ONE / (T[M] * s), XMIN),
        (rat(M, M + 1) * lower(R[1] / r, T[1] / s, rat(2, 3)), NCURV),
    ]:
        not_less(a, b, "large negative neighbour")
    # F(-3)/F(1) divided by x^4.
    need(R[4].lo > T[M - 1].hi, "large positive neighbour")
    not_less(ONE - TWO * T[M], LINK3, "minus three link")
    l3 = lower(R[3] / R[2], T[3] / T[2], rat(4, 5))
    l2 = lower(R[2] / R[1], T[2] / T[1], l3)
    l1 = lower(R[1] / r, T[1] / s, l2)
    c0, c1, c2 = rat(M, M + 1), rat(M - 1, M), rat(M - 2, M - 1)
    far = c0 * c0 * c0 * c1 * c1 * c2
    not_less(far * l1 * l1 * l1 * l2 * l2 * l3, POS4, "positive quartic")
    not_less(l1, f, "floor")
    at0 = f * f * f * l1 * l1 * l2
    at1 = l1 * l1 * l1 * f * f * l1
    at2 = l1 * l1 * l1 * l1 * l1 * f
    not_less(far * lower(at0, at1, at2), NEG4, "negative quartic")
    need(0 < move.lo <= move.hi < GRID, "partial transfer")
    # Cubic moment, including the isolation estimate for x <= 1.
    far3 = c0 * c0 * c1
    not_less(far3 * l1 * l1 * l2, POS3, "positive cubic")
    not_less(far3 * f * f * l1, NEG3, "negative cubic")
    not_less(rat(M - 2, M - 1) * f, CFREE, "step 2 curvature")
    not_less(CFREE * CFREE * CFREE, ISO3, "small-side isolation")
    not_less(rat(M - 1, M) * l1, NCURV, "no fixed height 1")
    need(T[M].hi < R[1].lo, "small ratio excludes low positive heights")
    for j in range(6):
        lhs = U[j + 3] / U[abs(j - 2)]
        rhs = V[M + j] / V[M - 1 - j]
        not_less(lhs, rhs, ("cross-edge at -2", j))
    not_less(U[9] / U[4], V[13], "five ratios")
    not_less(rat(4, 9), T[13] * T[14], "five ratio induction")
    not_less(gain * CFREE * CFREE, loss, "two small ratios")
    # Both sides beyond the cutoff.
    dk = D * KFREE
    rhs = loss + dk * KFREE
    not_less(
        rat(27) * dk * dk * (gain + extra * KFREE * KFREE) * CFREE * NCURV,
        rhs * rhs * rhs,
        "two positive sides, both large",
    )
    not_less(dk * (TWO * r / T[M] - KFREE), loss, "both have height one")
    not_less(paid_closed * EPS * SOPEN, loss, "side derivative")
    not_less(D * AOPEN * XMIN / (ONE + EPS), loss, "two negative sides")
    not_less(D * AOPEN * XMIN * KFREE, loss, "mixed, large ratio")
    for curv, mass in [(CFREE, POS3), (NCURV, ISO3)]:
        need(support(dk, gain * curv * CFREE, loss, ZERO, cubic_pay * mass * POS3),
             "two free via support")
        need(support(dk * AOPEN, gain * curv * NCURV * BOPEN, loss,
                     ZERO, cubic_pay * mass * NEG3 * AOPEN), "mixed via support")


def records(i):
    out = []
    rng = range(1 - CUTOFF, CUTOFF)
    for a, b in product(rng, repeat=2):
        if i == 0 and a > b:
            continue
        data = profile(i, a, b)
        free_tests(data, (i, a, b))
        pl, ph, rate, twos, iso, rest, neg, deep = data

        # Lower endpoints in helpful terms and upper endpoints in the
        # adverse term. Each number in L has denominator GRID.
        def L(xs):
            return tuple(max(0, v.lo) for v in xs)

        out.append(
            (
                L(pl),
                tuple(z.hi for z in ph),
                max(0, rate.lo),
                L(twos),
                L(iso),
                L(rest),
                L(neg), L(deep),
                (i, a, b),
            )
        )
    return out


def cuts(n, m):
    choices = []
    # Enumerate nested increasing Boolean tables L <= H in the two statuses.
    cells = tuple(product(range(n), range(m)))
    ups = [
        t
        for t in product((0, 1), repeat=n * m)
        if all(
            t[a] <= t[b]
            for a, (i, j) in enumerate(cells)
            for b, (k, col) in enumerate(cells)
            if i <= k and j <= col
        )
    ]
    edges = [
        (i * m + j, k * m + col, c)
        for (i, j) in cells
        for (k, col) in cells
        for c in [j if i != k else m + i]
        if (k - i, col - j) in ((1, 0), (0, 1))
    ]
    for lo, hi in product(ups, repeat=2):
        if lo == hi or any(x > y for x, y in zip(lo, hi)):
            continue
        required = tuple(i for i in range(n * m) if hi[i] > lo[i])
        closed = tuple(c for a, b, c in edges if lo[b] > lo[a])
        opened = tuple(c for a, b, c in edges if hi[b] > hi[a])
        choices.append((required, closed, opened))
    return choices


def check_symmetry():
    # Terminals 0,1. The two pairs are (2,3) and (4,5), corners 2 and 4.
    def partitions(t):
        if len(t) == 6:
            yield t
        else:
            for k in range(max(t) + 2):
                yield from partitions(t + (k,))

    total = series = 0
    for labels in partitions((0,)):
        total += 1

        def connects(*links):
            state = list(labels)
            for a, b in links:
                x, y = state[a], state[b]
                state = [x if k == y else k for k in state]
            return state[0] == state[1]

        e, f2, bridge = (2, 3), (4, 5), (2, 4)
        if connects(e) or connects(f2) or not connects(e, f2):
            continue
        series += 1
        for node in range(6):
            need(not connects(e, (node, 2)) or not connects(f2, (node, 4)),
                 ("two bypasses", labels, node))
        need(connects(bridge) or not connects(bridge, e) or not connects(bridge, f2),
             ("series test", labels))
    need(total == 203 and series == 8, "partition enumeration")


def finite_checks():
    A, B = records(0), records(1)
    cuts_by_size = {(n, m): cuts(n, m) for n, m in product([1, 2], repeat=2)}
    d, z, t = D.lo, gain.lo, loss.hi
    b0, b1 = paid_closed.lo, paid_open.lo
    count = 0
    via_zero = D * (g - f) / g
    via_minus = extra * all_nonpositive((0, -1, 0))[-1] / TWO
    via_two = cubic_pay * (U[2] * V[2] / g) * all_nonpositive((0, -2, 0))[3]
    via_attach = cubic_pay * (U[2] * V[2] / g) * all_nonpositive((0, -2, 0))[4] / TWO
    # Prove most of the first inequalities by small signed integer products.
    def small(row):
        need(min(row) >= 0, "sign in the integer comparison")
        a = max(row) or 1
        return [v * 1073741824 // a for v in row[:4]] + [(row[4]*1073741824+a-1)//a]

    def right(item):
        _, ph, _, twos, iso, rest, neg, _, _ = item
        return [small((iso[j]+rest[j], iso[j], twos[j], neg[j], ph[j])) for j in range(2)]

    def left(item):
        _, ph, _, twos, iso, rest, neg, _, _ = item
        return [small((d*iso[j], d*rest[j], z*twos[j], extra.lo*neg[j], t*ph[j]))
                for j in range(2)]

    Y = np.array([right(x) for x in B], dtype=np.int64).reshape(-1, 5)
    Y[:,4] *= -1
    X = np.array([left(x) for x in A], dtype=np.int64).reshape(-1, 5)
    for ia, (pl, ph, rate, twos, iso, rest, neg, deep, ha) in enumerate(A):
        if ia % 32 == 0:
            block = X[2*ia:2*ia+64] @ Y.T
            unsafe = (block.reshape(-1, 2, len(B), 2) < 0).any(axis=(1,3))
        remaining = np.flatnonzero(unsafe[ia % 32])
        count += len(B)-len(remaining)
        n = 1 + (ph[1] > 0)
        # One factor of GRID from the coefficient, two from the two profiles.
        row = tuple(
            (d * iso[i], d * rest[i], z * twos[i], t * ph[i], extra.lo * neg[i]) for i in range(n)
        )
        for ib in remaining:
            ql, qh, speed, more, alone, touch, below, other, hb = B[ib]
            m = 1 + (qh[1] > 0)
            total = (alone[0] + touch[0], alone[1] + touch[1])
            values = [
                ii * total[j] + rr * alone[j] + zz * more[j] - tt * qh[j] + ee * below[j]
                for ii, rr, zz, tt, ee in row
                for j in range(m)
            ]
            count += 1
            if min(values) >= 0:
                continue
            for ii in range(n):
                for jj in range(m):
                    values[ii * m + jj] += cubic_pay.lo * max(
                        deep[2 + ii] * other[4 + jj], deep[4 + ii] * other[2 + jj]
                    )
            if min(values) >= 0:
                continue
            if deep[0] and other[0]:
                need(m == n == 1, "free sides")
                values[0] += reward.lo * max(deep[0] * other[1], deep[1] * other[0])
                if values[0] >= 0:
                    continue
            # Y may serve two end targets. Z can serve only the target c.
            share = 1 if hb == (1, 0, 0) else 2
            slopes = [share * rate * ql[j] for j in range(m)] + [2 * speed * pl[i] for i in range(n)]
            for required, closed, opened in cuts_by_size[n, m]:
                v = sum(values[i] for i in required)
                if v < 0:
                    v += b0 * sum(slopes[i] for i in closed) + b1 * sum(slopes[i] for i in opened)
                    # If both pairs are necessary, use half the joint
                    # comparison in Section 5.3 for each of the two targets.
                    if v < 0 and hb == (1, 0, 0):
                        for k in range(n):
                            if 2 * k + 1 in required and 2 * k not in required:
                                v += GRID * min(via_zero.lo * iso[k] + via_two.lo * deep[4+k],
                                                via_minus.lo * neg[k])
                                # When the two edges are in series, at most one bypass exists.
                                v += D.lo * rest[k] * touch[1] // 2
                                v += GRID * via_attach.lo * deep[6+k]
                    need(v >= 0, ("pivotal table", ha, hb, required, closed, opened))
    return count


def lower_temperature():
    global D, extra, loss, cubic_pay, reward, progress
    check_symmetry()
    check_diagonal()
    # Affine speeds. Columns correspond to items 1 and 2 together,
    # then 6, 8, 7. Item 3 moves at unit speed after the split.
    rates = [(9736, 12723, 5765, 19800), (10264, 7277, 14235, 200)]
    need(all(sum(column) == 20000 for column in zip(*rates)), "total progress")
    for endpoint, speeds in enumerate(rates):
        need(min(speeds) > 0, "positive speeds")
        progress = rat(endpoint)
        common, one, two, three = (rat(k, 10000) for k in speeds)
        D = delta / TWO * common
        loss = loss_base * common
        extra = extra_base * one
        cubic_pay = U[2] * V[2] * shift * two
        reward = reward_base * three
        mixed.cache_clear()
        first_checks()
        tail_checks()
        count = finite_checks()
        need(count == CUTOFF * (2 * CUTOFF - 1)**3, "side coverage")
        print("Endpoint", endpoint, "verified", count, "side pairs", flush=True)
    return 1 / BETA


# Part II. Diagonal strip and spectral certificates.
Q = 8
UNIT = F(1000001, 1000000)


def require(cond, msg="certificate inequality failed"):
    if not cond:
        raise ArithmeticError(msg)


def fac(n):
    return math.factorial(n)


def up(x):
    return F(int(x * 2**60) + 1, 2**60)


def root(x):
    require(x >= 0, "negative radicand")
    return F(math.isqrt(int(x * 2**120)) + 1, 2**60)


def compute_constants(d_edges, tilt):
    def log_bounds(r):
        x = r - 1
        require(0 < x < 1, "log series domain")
        lo = hi = F(0)
        for k in range(1, 22):
            term = (-1) ** (k - 1) * x**k / k
            if k % 2:
                hi = lo + term
            else:
                lo = hi + term
        return lo, hi

    def atan_bounds(x, terms):
        lo = hi = F(0)
        for k in range(terms):
            term = (-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
            if k % 2 == 0:
                hi = lo + term
            else:
                lo = hi + term
        return lo, hi

    _, a1_hi = atan_bounds(F(1, 5), 14)
    a2_lo, _ = atan_bounds(F(1, 239), 6)
    pi_hi = 4 * (4 * a1_hi - a2_lo)
    log_lo, _ = log_bounds(tilt)
    require(log_lo > 0 and pi_hi > 0, "positive log/pi")

    x_e = d_edges * log_lo**2 / pi_hi
    require(0 < x_e < 1, "x_e out of (0,1)")
    e_lo = sum(x_e**k / fac(k) for k in range(15))
    e_bound = F(int(e_lo * 10**15), 10**15)
    require(0 < e_bound < e_lo, "E enclosure")

    return e_bound


# ---- Untrusted single-site power sweeps ----
_a = 2 * np.pi * np.outer(np.arange(8), np.arange(8)) / 8
_k = [0, 4, 1, 2, 3]
_f = np.concatenate(
    (np.cos(_a[_k]), -np.sin(_a[1:4]))
)  # rows: Re f0, Re f4, Re f1..f3, Im f1..f3
_f = np.where(np.abs(_f) < 1e-12, 0, _f)
_g = (_f * np.array([1, 1] + [2] * 6)[:, None]).T / 8
FW = {np.dtype(t): _f.astype(t) for t in (np.float32, np.float64)}
BW = {np.dtype(t): _g.astype(t) for t in (np.float32, np.float64)}


def rf(a):
    return (FW[a.dtype] @ a.reshape(8, -1)).reshape(a.shape)  # real transform over Z_8


def irf(a):
    return (BW[a.dtype] @ a.reshape(8, -1)).reshape(a.shape)


def cj(a):
    a = a.copy()
    a[5:] *= -1
    return a


def mul(a, b):  # product of two transforms: 2 + 3*3 real products
    out = np.empty((8, a.shape[1], b.shape[2]), a.dtype)
    np.matmul(a[:2], b[:2], out=out[:2])
    p, q = a[2:5] @ b[2:5], a[5:] @ b[5:]
    r = (a[2:5] + a[5:]) @ (b[2:5] + b[5:])
    out[2:5] = p - q
    out[5:] = r - p - q
    return out


def Tr(a):
    return a.transpose(0, 2, 1)


def rev(v):
    return [Tr(g) for g in v[::-1]]


def cast(v, t):
    return [g.astype(t) for g in v]


def ov(a, b):
    x = np.ones((1, 1))
    for g, h in zip(a, b):
        x = (Tr(g) @ x @ h).sum(0)
    return float(x[0, 0])


def lqr(a):
    s = a.shape
    m = a.reshape(s[0] * s[1], s[2])
    if m.shape[0] > m.shape[1] > 8:
        try:
            b = m.astype(np.float64)
            g = b.T @ b
            d = 1 / np.sqrt(np.diag(g) + 1e-300)
            g = g * d * d[:, None]
            z = np.linalg.inv(np.linalg.cholesky(g)).T
            t = np.abs(z).max()
            z *= d[:, None]
            if t < 30:
                return (m @ z.astype(a.dtype)).reshape(s)
            if t < 3e5:
                return (b @ z).astype(a.dtype).reshape(s)
        except np.linalg.LinAlgError:
            pass
    q, _ = np.linalg.qr(m)
    return q.reshape(s[0], s[1], -1)


def sweep(v, w, y=None, srcs=(), back=False):
    """one single-site update of y ~ T_w v + sum c*s over (s, c) in srcs, left to right (and back); returns rev(y)/|y|, |y|"""
    K = len(v)
    dt = v[K // 2].dtype
    w = w.astype(dt)
    W = w[:, None, None]
    y = rev(v) if y is None else y
    n = len(srcs)
    tg = [rev(s) for s, _ in srcs]
    R = [None] * (K + 1)
    R[K] = W * np.ones((Q, 1, 1), dt)
    right_source = [[None] * (K + 1) for _ in srcs]
    for k in range(n):
        right_source[k][K] = np.ones((1, 1), dt)

    def rstep(j):
        return W * irf(mul(rf(v[j]), rf(W * irf(mul(rf(R[j + 1]), rf(Tr(y[j])))))))

    def ostep(j):
        for k in range(n):
            right_source[k][j] = ((tg[k][j] @ right_source[k][j + 1]) @ Tr(y[j])).sum(0)

    for j in range(K - 1, 0, -1):
        R[j] = rstep(j)
        ostep(j)
    L = [None] * (K + 1)
    L[0] = W * np.ones((Q, 1, 1), dt)
    r = [[None] * (K + 1) for _ in srcs]
    for k in range(n):
        r[k][0] = np.array([[srcs[k][1]]], dt)

    def center(j):
        F = rf(W * irf(mul(rf(L[j]), cj(rf(v[j])))))
        p = irf(mul(F, cj(rf(R[j + 1]))))
        b = [r[k][j] @ tg[k][j] for k in range(n)]
        for k in range(n):
            p = p + b[k] @ right_source[k][j + 1]
        return F, p, b

    for j in range(K - 1):
        F, p, b = center(j)
        y[j] = lqr(p)
        yt = Tr(y[j])
        L[j + 1] = W * irf(mul(cj(rf(yt)), F))
        for k in range(n):
            r[k][j + 1] = (yt @ b[k]).sum(0)
        if not back:
            R[j + 1] = None
            L[j] = None
    F, p, b = center(K - 1)
    j = K - 1
    if back:
        for j in range(K - 1, 0, -1):
            if j < K - 1:
                F, p, b = center(j)
            y[j] = Tr(lqr(Tr(p)))
            R[j] = rstep(j)
            ostep(j)
        F, p, b = center(0)
        j = 0
    sc = float(np.linalg.norm(p.astype(np.float64)))
    y[j] = p / dt.type(sc)
    return rev(y), sc


def nodes(n, th):  # shifts of a Chebyshev cycle on [-th, th], the largest first
    return sorted(
        (th * np.cos(np.pi * (2 * i + 1) / (2 * n)) for i in range(n)), key=lambda x: -abs(x)
    )


# ---- Certified circulant Gram enclosure ----
# certified Loewner enclosure of || T_w v + sum_k c_k u_k ||^2 using the block-circulant reduction
UU = 1.02 * 2.0**-53
_q = np.arange(Q)
_SUM = (_q[:, None] - _q[None, :]) % Q  # [l, s] = l - s


def cnt(m, nb):
    c = -(-m // nb)
    return -(-m // c) + c - 1  # roundings per path of mm with inner dimension m


def mm(a, b, nb):  # a @ b, the inner sum split into parts of length at most nb
    m = a.shape[-1]
    c = -(-m // nb)
    if c == 1:
        return a @ b
    e = [m * i // c for i in range(c + 1)]
    out = a[..., : e[1]] @ b[..., : e[1], :]
    for i in range(1, c):
        out += a[..., e[i] : e[i + 1]] @ b[..., e[i] : e[i + 1], :]
    return out


def conv(a, b, nb):  # c[l] = sum_s a[l-s] @ b[s]
    p, m, e = a.shape[1], a.shape[2], b.shape[2]
    x = mm(a.reshape(Q * p, m), b.transpose(1, 0, 2).reshape(m, Q * e), nb).reshape(Q, p, Q, e)
    out = np.zeros((Q, p, e))
    for s in range(Q):
        out += x[_SUM[:, s], :, s]
    return out


def conv_split(
    a, b
):  # the same through x^8-1 = (x-1)(x+1)(x^2+1)(x^4+1): 22 block products instead of 64
    p, m, e = a.shape[1], a.shape[2], b.shape[2]
    a4, b4, a3, b3 = a[:4] - a[4:], b[:4] - b[4:], a[:4] + a[4:], b[:4] + b[4:]
    a2, b2, a1, b1 = a3[:2] - a3[2:], b3[:2] - b3[2:], a3[:2] + a3[2:], b3[:2] + b3[2:]
    c0 = ((a1[0] + a1[1]) @ (b1[0] + b1[1])) * 0.125
    c1 = ((a1[0] - a1[1]) @ (b1[0] - b1[1])) * 0.125
    A = np.empty((2, p, 2, m))
    A[0, :, 0] = a2[0]
    A[1, :, 1] = a2[0]
    A[1, :, 0] = a2[1]
    A[0, :, 1] = -a2[1]
    c2 = (A.reshape(2 * p, 2 * m) @ b2.reshape(2 * m, e)).reshape(2, p, e) * 0.25
    A = np.empty((4, p, 4, m))
    for i in range(4):
        for j in range(4):
            A[i, :, j] = a4[i - j] if i >= j else -a4[i - j + 4]
    c4 = (A.reshape(4 * p, 4 * m) @ b4.reshape(4 * m, e)).reshape(4, p, e) * 0.5
    s0, s1 = c0 + c1, c0 - c1
    lo = np.stack((s0 + c2[0], s1 + c2[1], s0 - c2[0], s1 - c2[1]))
    return np.concatenate((lo + c4, lo - c4))


def check_cores(tr, k):
    require(len(tr) == k, "train length")
    prev = 1
    for g in tr:
        require(
            isinstance(g, np.ndarray) and g.ndim == 3 and g.dtype in (np.float32, np.float64),
            "core type",
        )
        require(g.shape[0] == Q and g.shape[1] == prev and 0 < g.shape[2] <= 2400, "core shape")
        require(np.isfinite(g).all() and np.abs(g).max() < 1e15, "core entries")
        prev = g.shape[2]
    require(prev == 1, "last bond")


def check_weights(w):
    require(
        isinstance(w, np.ndarray) and w.shape == (Q,) and w.dtype == np.float64,
        "weight shape/dtype",
    )
    require(np.isfinite(w).all() and (w > 1e-3).all() and (w < 1.0).all(), "weight range")


def gram_circ(v_tr, w, extras=(), side=1, fast=False, nb=112, matrix=False):
    """Enclose the Gram matrix of T_w v_tr and scaled extra trains.

    The stored leading block is block circulant. Mixed blocks need two
    cyclic convolutions per site. The initial weights bound each exact
    weight with relative allowance 2^-51. See README Sections 14.3-5.
    By default bound the squared norm of the sum of all the vectors.
    """
    require(side in (-1, 1), "side")
    check_weights(w)
    n = len(extras)
    K_ = len(v_tr)
    for tr in [v_tr] + [u for u, _ in extras]:
        check_cores(tr, K_)
    require(
        all(math.isfinite(float(c)) and abs(float(c)) < 1e15 for _, c in extras), "coefficients"
    )
    W3 = w[:, None, None]
    cv = conv_split if fast else (lambda a, b: conv(a, b, nb))
    wm = float(w.max())
    ct = (lambda m: 4 * m) if fast else (lambda m: cnt(m, nb))
    kap = np.array(
        [
            [
                [
                    np.sum(w[(e + _q) % Q] * w[(e + _q + d) % Q] * w[_q] * w[(_q - m) % Q])
                    for m in range(Q)
                ]
                for d in range(Q)
            ]
            for e in range(Q)
        ]
    )
    kz = np.zeros((Q, Q, Q))  # [b, m, a] -> kap[e, d, m], b = e+m, a = e+d
    wt3 = np.zeros((Q, Q, Q, Q))  # [s, b, t, a] -> w[b+t], a = s-b-t
    for e in range(Q):
        for d in range(Q):
            for m in range(Q):
                kz[(e + m) % Q, m, (e + d) % Q] = kap[e, d, m]
    for b in range(Q):
        for t in range(Q):
            for a in range(Q):
                wt3[(a + b + t) % Q, b, t, a] = w[(b + t) % Q]
    wbt = w[(_q[:, None] + _q[None, :]) % Q]  # [b, t] = w[b+t]
    pick = (_q[:, None] + _q[None, :]) % Q
    C = np.array([float(np.sum(w * np.roll(w, -d))) for d in range(Q)])[:, None, None]
    r0 = np.full(1, 32 * UU * float(C.sum()))  # error row sums of the leading block
    Y0 = [np.full((Q, 1, 1), float(c)) for _, c in extras]
    M = [[np.full((1, 1), float(a) * float(b)) for _, b in extras] for _, a in extras]
    ag = None
    an = [None] * n
    di = 1

    def left_maj(k):  # sum_j w_j 1^T |Y0k[j]| majorant
        if ag is None:
            return (Q if fast else 1) * (W3 * np.abs(Y0[k])).sum((0, 1))
        if fast:
            return (
                Q * wm * wm * (ag.sum((0, 1)) @ an[k].sum(0))
            )  # the split products are bounded shift by shift, hence Q
        a1 = ag.sum(1)
        return np.einsum("ti,tie->e", (wbt * w[None, :]).T @ a1, an[k])

    for s in range(K_):
        us = [np.asarray(u[s], np.float64) for u, _ in extras]
        ab = [np.abs(u) for u in us]
        rows = np.zeros((Q, C.shape[1]))
        pads = [np.zeros(u.shape[2]) for u in us]
        nk = []
        # Complete each mixed block and form both its row and column allowances.
        for k in range(n):
            u1 = ab[k].sum(2)
            c = (ct(di) + ct(us[k].shape[1]) + 64) * UU
            if fast:
                R = (
                    wm * np.abs(Y0[k]).sum((0, 1))
                    if ag is None
                    else wm * wm * (ag.sum(0) @ (an[k].sum(0) @ u1.sum(0)))
                )[None] * (u1.sum() if ag is None else 1.0)
            elif ag is None:
                R = np.stack(
                    [
                        sum(w[j] * (np.abs(Y0[k][j]) @ u1[(t - j) % Q]) for j in range(Q))
                        for t in range(Q)
                    ]
                )
            else:
                V = (an[k] @ u1.T) * W3  # [t, i, a]
                B = (
                    ag.reshape(-1, ag.shape[2]) @ V.transpose(1, 0, 2).reshape(ag.shape[2], Q * Q)
                ).reshape(Q, -1, Q, Q)
                R = wt3.reshape(Q, -1) @ B.transpose(0, 2, 3, 1).reshape(Q**3, -1)
            rows += c * R
            pads[k] += c * (left_maj(k) @ ab[k].sum(0))
            nk.append(Tr(cv(Tr(us[k]), Tr(Y0[k] * W3))))
        for k in range(n):
            for left in range(k, n):
                am = np.abs(M[k][left])
                c = (us[k].shape[1] + us[left].shape[1] + 24) * UU
                pads[k] += c * np.einsum("zie,zi->e", ab[k], ab[left].sum(2) @ am.T)
                if left > k:
                    pads[left] += c * np.einsum("zie,zi->e", ab[left], ab[k].sum(2) @ am)
                M[k][left] = (Tr(us[k]) @ M[k][left] @ us[left]).sum(0)
            M[k][k] = (M[k][k] + M[k][k].T) * 0.5
        # A common diagonal on every leading residue preserves the cyclic form.
        p0 = (r0 + rows.max(0)) * (1 + 1e-9) + 1e-135
        require(np.isfinite(p0).all() and p0.min() >= 0, "row sums")
        C[0].flat[:: C.shape[1] + 1] += side * p0
        for k in range(n):
            require(np.isfinite(pads[k]).all() and pads[k].min() >= 0, "row sums")
            M[k][k].flat[:: M[k][k].shape[0] + 1] += side * (pads[k] * (1 + 1e-9) + 1e-135)
            require(
                np.isfinite(nk[k]).all()
                and all(np.isfinite(M[k][left]).all() for left in range(k, n)),
                "extras range",
            )
        require(np.isfinite(C).all() and np.abs(C).max() < 1e100, "C range")
        require(
            all(
                np.abs(nk[k]).max() < 1e100
                and all(np.abs(M[k][left]).max() < 1e100 for left in range(k, n))
                for k in range(n)
            ),
            "extras size",
        )
        g = np.asarray(v_tr[K_ - 1 - s], np.float64)
        ro, ri = g.shape[1], g.shape[2]
        ag = np.abs(g)
        # Leading recurrence (24) and its absolute row majorant.
        G = mm(g.reshape(Q * ro, ri), C.transpose(1, 0, 2).reshape(ri, Q * ri), nb).reshape(
            Q, ro, Q, ri
        )
        X = (np.abs(C) @ ag.sum(1).T).transpose(1, 0, 2).reshape(ri, Q * Q)  # [i, (m, a)]
        Z = (
            (ag.reshape(Q * ro, ri) @ X)
            .reshape(Q, ro, Q, Q)
            .transpose(1, 0, 2, 3)
            .reshape(ro, -1)
        )
        r0 = (2 * cnt(ri, nb) + 64) * UU * (Z @ kz.reshape(-1))
        Cn = np.zeros((Q, ro, ro))
        gt = Tr(g)
        for e in range(Q):
            Se = (kap[e, :5] @ G[pick[e], :, _q].reshape(Q, -1)).reshape(5, ro, ri)
            Cn[:5] += mm(Se, gt[pick[e, :5]], nb)
        Cn[0] = (Cn[0] + Cn[0].T) * 0.5
        Cn[4] = (Cn[4] + Cn[4].T) * 0.5
        for d in (1, 2, 3):
            Cn[8 - d] = Cn[d].T
        for k in range(n):
            an[k] = np.abs(nk[k])
            Y0[k] = cv(g, nk[k] * W3)
        C = Cn
        di = ri
    # Keep a Gram bound for arbitrary terminal combinations.
    G = [[F(0) for _ in range(n + 1)] for _ in range(n + 1)]

    def pad(value):
        return F(float(value)) * F(1000001, 1000000) + F(1, 10**130)

    G[0][0] = sum((F(float(v)) for v in C.flat), F(0)) + side * pad(r0[0])
    for k in range(n):
        for other in range(k, n):
            G[k + 1][other + 1] = G[other + 1][k + 1] = F(float(M[k][other][0, 0]))
        G[0][k + 1] = G[k + 1][0] = sum(
            F(float(y)) * F(float(wq)) for y, wq in zip(Y0[k][:, 0, 0], w)
        )
        p = pad((ct(di) + 64) * UU * float(left_maj(k)[0]))
        G[0][0] += side * p
        G[k + 1][k + 1] += side * p
    if matrix:
        return G
    return sum(map(sum, G))


def temperature_upper():
    require(np.finfo(np.float64).eps == 2.0**-52, "binary64 eps required")
    require(Q == 8, "Q=8 required")
    K, beta, tilt, c_scale = 192, F("1.10"), F(101, 100), F(697, 1000)
    # untrusted search parameters: rank of the trial vector for lambda_0, sweep schedule, source strength, Chebyshev interval
    w_low = 96
    ranks = (
        (48, (-2, 16, -2)),
        (80, (-2, 15, -2, 11, -2)),
        (112, (-1, 7, -2)),
        (176, (-1, 4, -2)),
        (272, (-4,)),
    )
    alpha, theta, n_sl = 0.000104, 0.985, 64
    t_start = time.time()

    def log(*a):
        print("[%5.1f s]" % (time.time() - t_start), *a, file=sys.stderr, flush=True)

    d_edges = 2 * K + 1
    e_bound = compute_constants(d_edges, tilt)

    i_og, j_og = np.ogrid[:Q, :Q]
    circ = (j_og - i_og) % Q
    plus = (i_og + j_og) % Q
    minus = (i_og - j_og) % Q
    ridx = (j_og - i_og) % Q

    def coefficients(z):
        require(z > 0, "tilt positive")
        lo = [F(0)] * Q
        hi = [F(0)] * Q
        for n in range(-30, 31):
            a = abs(n)
            s_val = sum((beta / 2) ** (a + 2 * j) / (fac(j) * fac(a + j)) for j in range(24))
            rem = 2 * (beta / 2) ** (a + 48) / (fac(24) * fac(a + 24))
            t_pow = z**n
            lo[n % Q] += s_val * t_pow
            hi[n % Q] += (s_val + rem) * t_pow
        tail = 8 * (beta * max(z, 1 / z) / 2) ** 31 / fac(31)
        out = np.empty(Q, dtype=np.float64)
        for d in range(Q):
            l_val = c_scale * lo[d]
            u_val = c_scale * (hi[d] + tail)
            val = float((l_val + u_val) / 2)
            require(math.isfinite(val) and 1e-3 < val < 1.0, "weight range")
            v_f = F(val)
            require(
                v_f * (1 - F(1, 2**51)) <= l_val and u_val <= v_f * (1 + F(1, 2**51)),
                "weight rational enclosure",
            )
            out[d] = val
        return out

    def balance(
        v, dt=np.float64
    ):  # diagonal rescaling of the bonds; the represented vector stays a free trial choice
        x = np.ones((1, 1))
        s0 = np.ones(1)
        out = []
        for g in v:
            g = np.asarray(g, np.float64)
            x = (Tr(g) @ (x @ g)).sum(0)
            s1 = np.maximum(np.diag(x), 1e-30) ** 0.25
            out.append((g * s0[None, :, None] / s1[None, None, :]).astype(dt))
            s0 = s1
        out[-1] = (out[-1] * s0[0]).astype(dt)
        return out

    w0 = coefficients(F(1))
    wt = coefficients(tilt)

    def check_train(tr, max_entry=1e15, nonneg=False, max_bond=2048):
        require(len(tr) == K, "train length")
        prev = 1
        for g in tr:
            require(
                isinstance(g, np.ndarray) and g.ndim == 3 and g.dtype == np.float64,
                "core type/ndim",
            )
            require(
                g.shape[0] == Q and g.shape[1] == prev and 0 < g.shape[2] <= max_bond,
                "core bond shape",
            )
            require(np.isfinite(g).all(), "non-finite core")
            if nonneg:
                require(g.min() >= 0.0 and g.max() < max_entry, "nonneg core range")
            else:
                require(np.abs(g).max() < max_entry, "core entry range")
            prev = g.shape[2]
        require(prev == 1, "trailing bond != 1")

    def product(x):
        arr = np.asarray(x, dtype=np.float64)
        require(arr.shape == (Q,) and np.isfinite(arr).all(), "product vector")
        return [arr[:, None, None].copy() for _ in range(K)]

    def reverse(v):
        return [g.transpose(0, 2, 1) for g in v[::-1]]

    def plain(v):
        yield np.ones((1, 1, 1), dtype=np.float64)
        for g in v:
            yield np.asarray(g, np.float64)
        yield np.ones((1, 1, 1), dtype=np.float64)

    def combined_plain(a, b, coeff):  # the train a + coeff*b, one core at a time
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            if i == 0:
                yield np.concatenate((x, coeff * y), axis=2)
            elif i == K + 1:
                yield np.concatenate((x, y), axis=1)
            else:
                z = np.zeros(
                    (x.shape[0], x.shape[1] + y.shape[1], x.shape[2] + y.shape[2]),
                    dtype=np.float64,
                )
                z[:, : x.shape[1], : x.shape[2]] = x
                z[:, x.shape[1] :, x.shape[2] :] = y
                yield z

    def image(v, w):
        out = []
        for g in v:
            r, c = g.shape[1], g.shape[2]
            t = np.empty((Q, Q, r, Q, c), dtype=np.float64)
            for z in range(Q):
                t[z] = (w[plus[z]] * w)[None, None, :, None] * g[minus[:, plus[z]]].transpose(
                    0, 2, 1, 3
                )
            out.append(t.reshape(Q, Q * r, Q * c))
        out[0] = (w @ out[0].reshape(Q, Q, -1))[:, None, :]
        out[-1] = out[-1].reshape(Q, -1, Q).sum(2)[:, :, None]
        return reverse(out)

    def gram_plain(cores, side=1):
        require(side in (-1, 1), "gram_plain args")
        count = 0
        x = np.ones((1, 1), dtype=np.float64)
        for idx, c in enumerate(cores):
            count += 1
            require(
                isinstance(c, np.ndarray)
                and c.ndim == 3
                and c.dtype == np.float64
                and np.isfinite(c).all(),
                "gram_plain core",
            )
            q_dim, m, n = c.shape
            require(q_dim == (1 if idx in (0, K + 1) else Q), "gram_plain physical dim")
            require(0 < m <= 2400 and 0 < n <= 2400 and x.shape == (m, m), "gram_plain shape")
            require(np.abs(c).max() < 1e15 and np.abs(x).max() < 1e100, "gram_plain range")
            v = np.abs(c)
            r = (v.transpose(0, 2, 1) @ (np.abs(x) @ v.sum(2)[..., None])).sum(0)[:, 0]
            require(np.isfinite(r).all() and (r >= 0.0).all(), "gram_plain row sum")
            x = (c.transpose(0, 2, 1) @ x @ c).sum(0)
            x = (x + x.T) * 0.5
            x.flat[:: n + 1] += side * ((m + 32) * 2.0**-51 * r + 1e-135)
            require(np.isfinite(x).all() and np.abs(x).max() < 1e100, "gram_plain x range")
        require(
            count == K + 2 and x.shape == (1, 1) and np.isfinite(x.item()), "gram_plain terminal"
        )
        val = F(float(x.item()))
        if side == 1:
            require(val >= 0, "gram_plain negative upper")
        return val

    def norm(v):
        check_train(v)
        return root(gram_plain(plain(v), side=1))

    def lower_dot(a, b):
        check_train(a)
        check_train(b)
        p_lo = gram_plain(combined_plain(plain(a), plain(b), 1.0), side=-1)

        m_hi = gram_plain(combined_plain(plain(a), plain(b), -1.0), side=1)
        return (p_lo - m_hi) / 4

    def from_left_blas(a, left, w):
        h, j = left.shape[1], a.shape[2]
        m = (left[:, None] @ a[None, :]).reshape(Q, Q, h, j)
        n = m[np.arange(Q)[None, :], ridx].sum(1)
        return (w[plus] * w[None, :])[:, :, None, None] * n[plus]

    def pos_ip_t(xs, ys, w, sign):
        """Positive enclosure of <xs, T_w ys> with directed per-site padding and exact Fraction sum."""
        require(sign in (-1, 1), "pos_ip_t sign")
        check_train(xs, max_entry=1e10, nonneg=True, max_bond=64)
        check_train(ys, max_entry=1e10, nonneg=True, max_bond=64)
        check_weights(w)
        rev_xs = reverse(xs)
        left = w[:, None, None].copy()
        for jj in range(K):
            a = from_left_blas(ys[jj], left, w)
            left = np.maximum(
                0.0,
                (rev_xs[jj].transpose(0, 2, 1)[:, None] @ a).sum(0) * (1.0 + sign * 1e-11)
                + sign * 1e-150,
            )
            require(
                np.isfinite(left).all() and left.min() >= 0.0 and left.max() < 1e100,
                "pos_ip_t range",
            )
            require(max(left.shape) <= 64, "pos_ip_t dim")
        require(left.shape == (Q, 1, 1), "pos_ip_t terminal shape")
        return sum(F(float(x)) for x in left.ravel())

    def pos_ip_tt(xs, ys, w, sign):
        """Positive enclosure of <T_w xs, T_w ys> via Kraus-factorized 512x512 steps."""
        require(sign in (-1, 1), "pos_ip_tt sign")
        check_train(xs, max_entry=1e10, nonneg=True, max_bond=64)
        check_train(ys, max_entry=1e10, nonneg=True, max_bond=64)
        check_weights(w)
        x_mat = np.ones((Q, Q), dtype=np.float64)
        for s in range(K):
            ga = xs[K - 1 - s]
            gu = ys[K - 1 - s]
            ra_in, ra_out = ga.shape[2], ga.shape[1]
            ru_in, ru_out = gu.shape[2], gu.shape[1]
            require(
                x_mat.shape == (Q * ra_in, Q * ru_in) and max(x_mat.shape) <= 512,
                "pos_ip_tt X shape",
            )
            x4 = x_mat.reshape(Q, ra_in, Q, ru_in)
            xw = x4 * w[:, None, None, None] * w[None, None, :, None]
            m4 = np.zeros_like(x4)
            for z in range(Q):
                m4 += np.roll(xw, (z, z), axis=(0, 2))
            m4 *= w[:, None, None, None] * w[None, None, :, None]
            m_mat = np.maximum(
                0.0, m4.reshape(Q * ra_in, Q * ru_in) * (1.0 + sign * 1e-11) + sign * 1e-150
            )
            require(
                np.isfinite(m_mat).all() and m_mat.min() >= 0.0 and m_mat.max() < 1e100,
                "pos_ip_tt M range",
            )
            ba = ga[circ].transpose(0, 3, 1, 2).reshape(Q * ra_in, Q * ra_out)
            bu = gu[circ].transpose(0, 3, 1, 2).reshape(Q * ru_in, Q * ru_out)
            x_mat = np.maximum(0.0, (ba.T @ m_mat @ bu) * (1.0 + sign * 1e-11) + sign * 1e-150)
            require(
                np.isfinite(x_mat).all()
                and x_mat.min() >= 0.0
                and x_mat.max() < 1e100
                and max(x_mat.shape) <= 512,
                "pos_ip_tt X range",
            )
        require(x_mat.shape == (Q, Q), "pos_ip_tt terminal shape")
        tot = F(0)
        w_f = [F(float(x)) for x in w]
        for i in range(Q):
            for j in range(Q):
                tot += w_f[i] * F(float(x_mat[i, j])) * w_f[j]
        if sign == 1:
            return tot * (1 + F(1, 10**13))
        return max(F(0), tot * (1 - F(1, 10**13)))

    def scale_pos(cores):
        check_train(cores, max_entry=1e10, nonneg=True, max_bond=64)
        _, n_est = compress(cores, max(g.shape[2] for g in cores))
        require(math.isfinite(n_est) and n_est > 0.0, "n_est range")
        s_core = float(n_est ** (1.0 / K)) * (1.0 + 1e-7 / K + 1e-10)
        require(math.isfinite(s_core) and 0.05 < s_core < 10.0, "s_core range")
        scaled = [g / s_core for g in cores]
        check_train(scaled, max_entry=1e10, nonneg=True, max_bond=64)
        for g in scaled:
            nz = g[g > 0.0]
            require(nz.size > 0 and float(nz.min()) > 1e-200, "scale_pos underflow guard")
        return scaled, F(s_core) ** K

    def compress(v, rank):
        left = []
        carry = np.ones((1, 1), dtype=np.float64)
        for g in v:
            a = carry @ g
            x, carry = np.linalg.qr(a.reshape(-1, a.shape[2]))
            left.append(x.reshape(Q, -1, x.shape[1]))
        right = []
        for g in left[:0:-1]:
            a = (g @ carry).transpose(1, 0, 2).reshape(g.shape[1], -1)
            u, s, vt = np.linalg.svd(a, full_matrices=False)
            carry = u[:, :rank] * s[:rank]
            right.append(vt[:rank].reshape(-1, Q, a.shape[1] // Q).transpose(1, 0, 2).copy())
        top = left[0] @ carry
        sc = float(np.linalg.norm(top))
        return [top / sc] + right[::-1], sc

    rng = np.random.default_rng(7)
    f32, f64 = np.float32, np.float64

    def rank_profile(rank, j, K):
        if rank <= 96:
            return rank
        return min(rank, max(32, 16 * round(rank * (math.sin(math.pi * j / K) ** 0.25) / 16)))

    def padded(
        v, rank, dt, eps
    ):  # v with bonds enlarged to at most rank, small noise in the new entries
        d = (
            [1]
            + [
                max(g.shape[2], min(rank_profile(rank, i + 1, K), Q ** min(i + 1, K - 1 - i, 5)))
                for i, g in enumerate(v[:-1])
            ]
            + [1]
        )
        out = []
        for i, g in enumerate(v):
            a = np.zeros((Q, d[i], d[i + 1]), dt)
            if a.shape != g.shape:
                a += (eps * rng.standard_normal(a.shape) / math.sqrt(Q * d[i])).astype(dt)
                a[:, : g.shape[1], : g.shape[2]] = 0
            a[:, : g.shape[1], : g.shape[2]] += g
            out.append(a)
        return out

    def grow(v, w, rank, dt=np.float32, **kw):  # one sweep with a randomly enlarged output space
        y = padded(rev(v), rank, dt, 1e-3)
        return cast(sweep(cast(v, dt), w, y=y, **kw)[0], f32)

    def relax(v, w, cycles, src=None, al=0.0):
        """Chebyshev cycles (n > 0) and plain steps (n < 0) for (sigma - T_w) v = al*src, |v| = 1; untrusted"""
        sig = None
        s0 = () if src is None else ((src, al),)
        for n in cycles:
            for x in nodes(n, theta) if n > 0 and sig else [0.0] * abs(n):
                v, s = sweep(v, w, srcs=s0 + (((v, -x * sig),) if x else ()))
                sig = s + (x * sig if x else 0.0)
        return v, sig

    delta = product(np.eye(Q)[0])
    free = product(np.full(Q, 0.5))

    def half_corr(w):
        return np.array([w @ np.roll(w, -j) for j in range(Q)], dtype=np.float64) * 0.5

    def first(w):  # T_w applied to the product vector 1/2
        u = product(half_corr(w))
        u[0] = u[0] * float(w.sum())
        return u

    # numerical spectral screen only -- not a proof
    vals=[]
    for label,w in [('free',w0),('tilt',wt)]:
        v=free
        for r,cyc in [(32,(-2,12)),(64,(-2,15)),(112,(-2,12)),(160,(-2,8))]:
            if v[K//2].shape[2]<r:v=grow(v,w,r)
            v,mu=relax(v,w,cyc)
            log('numeric only',label,r,mu)
        vals.append(float(mu))
    print('SCREEN',float(beta),vals,vals[1]/vals[0],float(e_bound),vals[1]/vals[0]-float(e_bound),flush=True)
    return None
temperature_upper()
