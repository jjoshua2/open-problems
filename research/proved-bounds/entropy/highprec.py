"""Independent evaluation of a small certificate with 40 digits: every step in mpmath, exchanges as dense matrices.
usage: python3 highprec.py [CLUSTER]        compares with check.py on a kagome (default) or chain cluster of 7 sites"""
import sys
from fractions import Fraction as Fr
import mpmath as mp
import numpy as np
import check, export, lattices
from paths import paths, word
from search import Problem

mp.mp.dps = 40


def exchange(P, j, S):
    p = P.p[S]; A = mp.zeros(len(p))
    for a, x in enumerate(p):
        for b, y in enumerate(p):
            if x[:j + 1] == y[:j + 1] and x[j + 2:] == y[j + 2:]:
                if x[j] != x[j + 2]: A[a, b] = 1
                else:
                    d = x[j] + 1
                    up = lambda z: z[j + 1] > z[j]
                    if a == b: A[a, b] = -mp.mpf(1) / d if up(x) else mp.mpf(1) / d
                    else: A[a, b] = mp.sqrt(mp.mpf(d - 1) * (d + 1)) / d
    return A


def value(cert, L):
    """-T ln lambda_max(Y) for the matrices L (floating point numbers taken as exact)."""
    lat, H, _ = check.geometry(cert)
    P, c = cert["clusters"][0]; T = mp.mpf(cert["T"][0]); n = len(P); R = paths(n); ix = {p: i for i, p in enumerate(P)}
    ex = {S: [exchange(R, j, S) for j in range(n - 1)] for S in R.dim}
    def D(w, S):
        A = mp.eye(R.dim[S])
        for j in w: A = ex[S][j] * A
        return A
    front = lambda sites: word([ix[p] for p in sites] + [i for i, p in enumerate(P) if p not in sites])
    SS = {0: mp.matrix([[-mp.mpf(3) / 4]]), 2: mp.matrix([[mp.mpf(1) / 4]])}
    terms = [([p, q], SS, mp.mpf(x.numerator) / x.denominator) for p, q, x in H[0]]
    for (i, j, A, B), X in zip(cert["overlaps"], cert["X"]):
        x = {q: mp.matrix(m.tolist()) for q, m in X.items()}; terms += [(A, x, mp.mpf(1)), (B, x, -mp.mpf(1))]
    group = [word([ix[m[p]] for p in P]) for m in lat.maps(P, P, n)]
    spec, top = {}, None
    for S, k in R.dim.items():
        M = mp.zeros(k)
        def embed(X, m):
            a = mp.zeros(k)
            for q, l in R.cut(m)[S]:
                for s in range(l.stop - l.start):
                    for t in range(l.stop - l.start): a[l.start + s, l.start + t] = X[q][s, t]
            return a
        for sites, X, f in terms: d = D(front(sites), S); M -= (f / T) * (d.T * embed(X, len(sites)) * d)
        M += embed({q: mp.matrix(x.tolist()) for q, x in L.items()}, n - len(c))
        A = mp.zeros(k)
        for w in group: d = D(w, S); A += d * M * d.T
        spec[S] = mp.eigsy((A + A.T) / (2 * len(group)))
    lam = mp.mpf(0)
    m = n - len(c)
    for q, x in L.items():
        k = len(x); r = mp.zeros(k)
        for S, (e, V) in spec.items():
            W = V * mp.diag([mp.exp(y) for y in e]) * V.T
            for q2, l in R.cut(m)[S]:
                if q2 == q:
                    for s in range(k):
                        for t in range(k): r[s, t] += mp.mpf(S + 1) / (q + 1) * W[l.start + s, l.start + t]
        l, V = mp.eigsy(mp.matrix(x.tolist()))
        y = V.T * r * V
        for s in range(k):
            for t in range(k):
                d = l[s] - l[t]
                y[s, t] *= mp.exp(-l[s]) if abs(d) < mp.mpf(10) ** -30 else d / (mp.exp(l[s]) - mp.exp(l[t]))
        lam = max(lam, max(mp.eigsy((y + y.T) / 2, eigvals_only=True)))
    return -T * mp.log(lam)


if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv) > 1 else "kagome"
    P, c = {"kagome": ([(1, 0), (1, -1), (2, -1), (3, -1), (3, -2), (0, -1), (1, -2)], [(1, 0)]), "chain": ([(i,) for i in range(7)], [(6,)]),
            "shastry:7/10": ([(0, 0), (1, 1), (0, 1), (1, 2), (2, 1), (-1, 2)], [(0, 0), (1, 1)])}[name]
    p = Problem(lattices.get(name), [(P, c)], level=3, log=None); p.start(.1); p.run(20, maxit=25, log=None, clip=1e-7, tol=1e-8)
    export.export(p, name, [], "/tmp/hp.npz")
    cert = check.load("/tmp/hp.npz"); lat, H, _ = check.geometry(cert)
    L = check.propose(cert, lat, H, 10)[0]
    P, c = cert["clusters"][0]
    terms = [(R, x, 1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])] + [(Q, x, -1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])]
    v, e, d = check.cluster_floor(check.Exponent(lat, P, c, cert["T"][0], H[0], terms), L)
    exact = value(cert, L)
    print(f"{name}: 40 digits {mp.nstr(exact, 16)}   check.py {-cert['T'][0] * v:.14f}   difference {float(exact + cert['T'][0] * mp.mpf(v)):.2e} (must be >= 0)")
