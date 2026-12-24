"""Proved two-sided full-CI energies of atoms in the STO-3G basis.  See README.md.

Everything from the published exponents to the last inequality is interval arithmetic (mpmath.iv):
the energy lies between the two printed numbers for the exact decimal basis below.
"""
from itertools import combinations
import numpy as np
from mpmath import iv, mpf, mp

iv.dps = 40
mp.dps = 40
# exponents of 1s and of 2s/2p; contraction coefficients are the same for every atom
C1 = ("0.15432897", "0.53532814", "0.44463454")
CS = ("-0.09996723", "0.39951283", "0.70011547")
CP = ("0.15591627", "0.60768372", "0.39195739")
ATOMS = {
    # charge, up, down, exponents of 1s, exponents of 2s and 2p
    "Be_q0_s0": (4, 2, 2, ('30.167871', '5.4951153', '1.4871927'), ('1.3148331', '0.3055389', '0.0993707')),
    "B_q0_s1": (5, 3, 2, ('48.791113', '8.8873622', '2.405267'), ('2.2369561', '0.5198205', '0.1690618')),
    "C_q0_s2": (6, 4, 2, ('71.616837', '13.045096', '3.5305122'), ('2.9412494', '0.6834831', '0.2222899')),
    "C_q1_s1": (6, 3, 2, ('71.616837', '13.045096', '3.5305122'), ('2.9412494', '0.6834831', '0.2222899')),
    "N_q0_s3": (7, 5, 2, ('99.106169', '18.052312', '4.8856602'), ('3.7804559', '0.8784966', '0.2857144')),
    "O_q0_s2": (8, 5, 3, ('130.70932', '23.808861', '6.4436083'), ('5.0331513', '1.1695961', '0.380389')),
    "F_q0_s1": (9, 5, 4, ('166.67913', '30.360812', '8.2168207'), ('6.4648032', '1.5022812', '0.4885885')),
    "Ne_q0_s0": (10, 5, 5, ('207.01561', '37.708151', '10.205297'), ('8.2463151', '1.9162662', '0.6232293')),
}


def integrals(e1, e2, Z):
    num = lambda t: [iv.mpf(x) for x in t]
    a1, a2 = num(e1), num(e2)
    pi = iv.pi
    s = lambda c, a: [(x * (2 * y / pi) ** iv.mpf("0.75"), y) for x, y in zip(num(c), a)]
    p = lambda c, a: [(x * (128 * y ** 5 / pi ** 3) ** iv.mpf("0.25"), y) for x, y in zip(num(c), a)]
    f = [(None, s(C1, a1)), (None, s(CS, a2))] + [(k, p(CP, a2)) for k in range(3)]
    n = 5
    pair = lambda i, j: [(c * d, a, b) for c, a in f[i][1] for d, b in f[j][1]]
    S = [[iv.mpf(0)] * n for _ in range(n)]
    h = [[iv.mpf(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if f[i][0] != f[j][0]:
                continue
            for c, a, b in pair(i, j):
                q = a + b
                o = (pi / q) ** iv.mpf("1.5")
                if f[i][0] is None:
                    S[i][j] += c * o
                    h[i][j] += c * (a * b / q * 3 * o - Z * 2 * pi / q)
                else:                       # <x|x> = o/(2q), kinetic 5ab/q, <x|1/r|x> = 2 pi/(3 q^2)
                    S[i][j] += c * o / (2 * q)
                    h[i][j] += c * (5 * a * b / q * o / (2 * q) - Z * 2 * pi / (3 * q * q))
    d = lambda x, y: 1 if x == y else 0

    def eri(i, j, k, l):
        left, right = [x for x in (f[i][0], f[j][0]) if x is not None], [x for x in (f[k][0], f[l][0]) if x is not None]
        if (len(left) + len(right)) % 2:
            return iv.mpf(0)
        t = iv.mpf(0)
        for c, a, b in pair(i, j):
            for e, g, m in pair(k, l):
                p_, q = a + b, g + m
                r = p_ * q / (p_ + q)
                base = 2 * pi ** iv.mpf("2.5") / (p_ * q * iv.sqrt(p_ + q))
                if not left and not right:
                    u = iv.mpf(1)
                elif len(left) == len(right) == 1:
                    u = d(left[0], right[0]) * r / (6 * p_ * q)
                elif len(left) == 2 and not right:
                    u = d(*left) * (1 / (2 * p_) - r / (6 * p_ ** 2))
                elif len(right) == 2 and not left:
                    u = d(*right) * (1 / (2 * q) - r / (6 * q ** 2))
                else:
                    (x, y), (z, w) = left, right
                    u = d(x, y) * d(z, w) * (1 / (4 * p_ * q) - r / (12 * q * p_ ** 2) - r / (12 * p_ * q ** 2)) \
                        + r ** 2 / (20 * p_ ** 2 * q ** 2) * (d(x, y) * d(z, w) + d(x, z) * d(y, w) + d(x, w) * d(y, z))
                t += c * e * base * u
        return t
    G = {}
    for i in range(n):
        for j in range(i + 1):
            for k in range(n):
                for l in range(k + 1):
                    if (i, j) >= (k, l):
                        v = eri(i, j, k, l)
                        for x, y in ((i, j), (j, i)):
                            for z, w in ((k, l), (l, k)):
                                G[x, y, z, w] = G[z, w, x, y] = v
    # orthonormal orbitals: 1s, then 2s without its 1s part, and the normalised 2p
    X = [[iv.mpf(0)] * n for _ in range(n)]          # new orbital m = sum_i X[i][m] old_i
    X[0][0] = 1 / iv.sqrt(S[0][0])
    o = S[0][1] / S[0][0]
    z = 1 / iv.sqrt(S[1][1] - S[0][1] * o)
    X[1][1], X[0][1] = z, -o * z
    for k in range(2, 5):
        X[k][k] = 1 / iv.sqrt(S[k][k])
    use = [[i for i in range(n) if not (X[i][m].a == 0 and X[i][m].b == 0)] for m in range(n)]
    H = [[sum(X[i][a] * X[j][b] * h[i][j] for i in use[a] for j in use[b]) for b in range(n)] for a in range(n)]
    W = {(a, b, c, e): sum(X[i][a] * X[j][b] * X[k][c] * X[l][e] * G[i, j, k, l]
                           for i in use[a] for j in use[b] for k in use[c] for l in use[e])
         for a in range(n) for b in range(n) for c in range(n) for e in range(n)}
    return H, W


def ci_matrix(H, W, nup, ndn):
    so = [(k, 0) for k in range(5)] + [(k, 1) for k in range(5)]
    dets = [u + tuple(5 + x for x in v) for u in combinations(range(5), nup) for v in combinations(range(5), ndn)]
    one = lambda p, q: H[so[p][0]][so[q][0]] if so[p][1] == so[q][1] else 0
    two = lambda p, q, r, s: W[so[p][0], so[r][0], so[q][0], so[s][0]] if so[p][1] == so[r][1] and so[q][1] == so[s][1] else 0
    anti = lambda p, q, r, s: two(p, q, r, s) - two(p, q, s, r)

    def element(A, B):
        x, y = [p for p in A if p not in B], [p for p in B if p not in A]
        if len(x) > 2:
            return iv.mpf(0)
        both = [p for p in A if p in B]
        sign = 1
        for t, D in ((x, A), (y, B)):                 # move the differing orbitals to the front
            for k, p in enumerate(t):
                sign *= (-1) ** (D.index(p) - k)
        if not x:
            return iv.mpf(0) + sum(one(p, p) for p in A) + sum(anti(p, q, p, q) for p, q in combinations(A, 2))
        if len(x) == 1:
            return sign * (iv.mpf(0) + one(x[0], y[0]) + sum(anti(x[0], p, y[0], p) for p in both))
        return sign * (iv.mpf(0) + anti(x[0], x[1], y[0], y[1]))
    return [[element(A, B) for B in dets] for A in dets]


def bounds(M):
    n = len(M)
    F = np.array([[float(x.mid) for x in row] for row in M])
    e, v = np.linalg.eigh(F)
    x = [iv.mpf(float(t)) for t in v[:, 0]]
    upper = sum(x[i] * M[i][j] * x[j] for i in range(n) for j in range(n)) / sum(t * t for t in x)
    low = iv.mpf(float(e[0])) - iv.mpf("2e-12")
    # exact elimination of M - low: positive pivots prove that no eigenvalue is below low
    A = [[M[i][j] - (low if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(n):
        if not A[k][k].a > 0:
            raise ArithmeticError("no proof")
        for i in range(k + 1, n):
            if A[i][k].a == 0 and A[i][k].b == 0:
                continue
            f = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - f * A[k][j]
    return low.a, upper.b


if __name__ == "__main__":
    for name, (Z, up, dn, e1, e2) in ATOMS.items():
        H, W = integrals(e1, e2, Z)
        lo, hi = bounds(ci_matrix(H, W, up, dn))
        print(f"Atom/{name}_sto3g  {mp.nstr(mpf(lo), 16)} <= E <= {mp.nstr(mpf(hi), 16)}  width {float(mpf(hi) - mpf(lo)):.1e}", flush=True)
