"""Test of the tables against an exact ground state on 4 x 4 sites.

Products of operators that fit into the cell without wrapping must have the same expansion there. For random
entries (i, j, r) of every block the direct mean <O_i' T_r O_j> is compared with the table, including the signs of the
symmetry classes, and every stationarity equation that fits. Usage: python3 check_exact.py 1/2 [entries per block]
"""
import itertools
import sys
from fractions import Fraction
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
import relax
from certify import tables

J = [Fraction(1), Fraction(sys.argv[1])]
MOST = int(sys.argv[2]) if len(sys.argv) > 2 else 60
L, N = 4, 16
states = np.arange(1 << N)
site = lambda p: (p[0] % L) * L + p[1] % L
P = relax.Relaxation(tables(), J)
bonds = [(site((x, y)), site((x + d[0], y + d[1])), j) for x in range(L) for y in range(L)
         for ds, j in zip(relax.BONDS, P.integer) for d in ds]


def pauli(v, s, axis):
    sign = 1 - 2 * ((states >> s) & 1)
    if axis == 3:
        return v * sign
    return v[states ^ (1 << s)] if axis == 1 else (1j * sign * v)[states ^ (1 << s)]


def dot(v, a, b):
    differ = ((states >> a) ^ (states >> b)) & 1
    return 2 * v[np.where(differ, states ^ (1 << a | 1 << b), states)] - v


def hamiltonian(v):
    v = v.ravel()
    return sum(j * dot(v, a, b) for a, b, j in bonds)


def two(v, a, b, p, q):
    return pauli(pauli(v, b, q), a, p)


def apply(t, s, v):
    """One component of each multiplet, as in words.cpp."""
    if t in (0, 2):
        v = 1j * pauli(v, s[0], 3)
        return v if t == 0 else dot(v, *s[1:])
    if t in (1, 6, 10):
        v = dot(v, *s[2:]) if t == 10 else v
        return two(v, *s[:2], 1, 2) + (1 if t == 6 else -1) * two(v, *s[:2], 2, 1)
    if t in (4, 9):
        v = dot(v, *s[:2])
        return dot(v, *s[2:]) if t == 9 else v
    if t in (5, 8):
        v = dot(v, *s[3:]) if t == 8 else v
        out = 0
        for p in itertools.permutations((1, 2, 3)):
            sign = np.linalg.det(np.eye(3)[[x - 1 for x in p]])
            out = out + sign * 1j * pauli(pauli(pauli(v, s[2], p[2]), s[1], p[1]), s[0], p[0])
        return out


w, v = eigsh(LinearOperator((1 << N,) * 2, matvec=hamiltonian, dtype=float), k=2, which="SA", tol=1e-12)
assert w[1] - w[0] > 1e-6
g, e0 = v[:, 0], w[0]


def matchings(s):
    if not s:
        yield ()
    for i in range(1, len(s)):
        for rest in matchings(s[1:i] + s[i + 1:]):
            yield ((s[0], s[i]),) + rest


eight = list(matchings(tuple(range(8))))
def loops(a, b):
    left, count = set(range(8)), 0
    maps = [dict(m) | {y: x for x, y in m} for m in (a, b)]
    while left:
        x, count = left.pop(), count + 1
        y = maps[0][x]
        while True:
            left.discard(y)
            y = maps[1][y]
            if y == x:
                break
            left.discard(y)
            y = maps[0][y]
    return count
inverse = np.linalg.pinv(np.array([[3.0**loops(a, b) for b in eight] for a in eight]), rcond=1e-10)
cache = {}


def moment(key):
    """Mean of a matching on the 4 x 4 cell; None if two of its sites coincide there."""
    key, pairs = int(key) & (1 << 63) - 1, []
    while key:
        pairs.append(tuple(site([c - relax.SIDE if c > relax.SIDE // 2 else c for c in divmod(x, relax.SIDE)])
                           for x in (key >> 9 & 511, key & 511)))
        key >>= 18
    sites = tuple(sorted(s for p in pairs for s in p))
    if len(set(sites)) < len(sites):
        return None
    if len(pairs) < 4:
        u = g.astype(complex)
        for axis, p in enumerate(pairs):
            for s in p:
                u = pauli(u, s, axis + 1)
        return np.vdot(g, u).real
    if sites not in cache:
        values = []
        for m in eight:
            u = g
            for a, b in m:
                u = dot(u, sites[a], sites[b])
            values.append(g @ u)
        cache[sites] = inverse @ values
    return cache[sites][eight.index(tuple(sorted(tuple(sorted(map(sites.index, p))) for p in pairs)))]


rng = np.random.default_rng(0)
y = {}
def value(row):
    total = 0
    for m, x in zip(row.indices, row.data):
        if m not in y:
            y[m] = moment(P.keys[m])
        total += x * y[m]
    return total


for b, B in enumerate(P.blocks):
    worst = done = nonzero = 0
    for e in rng.permutation(len(B.at)):
        pair, r = divmod(B.at[e], len(B.r))
        i, j, r = B.i[pair], B.j[pair], B.r[r]
        (ti, si), (tj, sj) = B.ops[i], B.ops[j]
        sj = [tuple(np.add(p, r)) for p in sj]
        every = np.array(list(si) + sj)
        if (np.ptp(every, axis=0) + 1 + B.kind > L).any():        # commutators add one neighbour at a time
            continue
        u, x = apply(ti, [site(p) for p in si], g.astype(complex)), apply(tj, [site(p) for p in sj], g.astype(complex))
        mean = np.vdot(u, 2 * (hamiltonian(x) - e0 * x) if B.kind else x) * B.factor[i] * B.factor[j]
        assert abs(mean.imag) < 1e-9
        known = value(P.A[P.start[b] + B.member[e]]) * np.sign(B.sign[e])
        worst, done, nonzero = max(worst, abs(mean.real - known)), done + 1, nonzero + (abs(known) > 1e-6)
        if done == MOST:
            break
    print(f"block {b}: {done} entries compared, {nonzero} nonzero, largest difference {worst:.1e}", flush=True)
    assert worst < 1e-9 and nonzero > MOST / 6
    if B.identity:
        for j, (t, s) in enumerate(B.ops):
            if (np.ptp(np.array(s), axis=0) + 1 > L).any():
                continue
            mean = np.vdot(g, apply(t, [site(p) for p in s], g.astype(complex))) * B.factor[j]
            assert abs(mean - value(P.A[P.start[b] + B.count + B.lone_member[j]]) * B.lone_sign[j]) < 1e-9
energy = value(relax.sp.csr_matrix(P.c))
print("energy per site", e0 / 4 / P.unit / N, energy)
assert abs(energy - e0 / 4 / P.unit / N) < 1e-10
count = 0
for q, (t, s) in zip(range(len(P.eq_ids)), [P.T.equalities[i] for i in P.eq_ids]):
    if (np.ptp(np.array(s), axis=0) + 2 <= L).all():
        assert abs(value(P.B[q])) < 1e-9
        count += 1
print(count, "stationarity equations hold; all passed")
