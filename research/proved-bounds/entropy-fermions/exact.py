"""Exact ground states of small cells against a certificate: the averaged marginal rho has tr K rho = E/V, S(c|A) >= 0, and lies above the floor.

usage: python3 exact.py certificates/NAME.npz            (a cluster of 5 or 6 sites)
Cells: rows of translations, with -1 for an antiperiodic direction.  Electrons are moved on the lattice of the certificate's model."""
import math, sys, time
from fractions import Fraction as Fr
from itertools import combinations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import check, models
from check_algebra import vectors
from paths import paths, word, lower, raise_


class Cell:
    """Sites of the torus Z^2 / <a, b>; find(p) gives the site and the sign picked up by an electron that is moved back into the cell."""

    def __init__(s, a, b, twist):
        s.a, s.b, s.D, s.twist = a, b, a[0] * b[1] - a[1] * b[0], twist
        s.ix = {}
        for x in range(-9, 10):
            for y in range(-9, 10): s.ix.setdefault(s.fold((x, y))[0], len(s.ix))
        s.n = len(s.ix); assert s.n == abs(s.D)

    def fold(s, p):
        i, j = (p[0] * s.b[1] - p[1] * s.b[0]) // s.D, (s.a[0] * p[1] - s.a[1] * p[0]) // s.D
        return (p[0] - i * s.a[0] - j * s.b[0], p[1] - i * s.a[1] - j * s.b[1]), s.twist[0] ** (i % 2) * s.twist[1] ** (j % 2)

    def find(s, p): q, g = s.fold(p); return s.ix[q], g


def popcount(x):
    c = np.zeros(x.shape, np.int64)
    while x.any(): c += x & 1; x = x >> 1
    return c


def ground(cell, kind, par, up, dn):
    """Energy and an orthonormal set of ground states; states are bit patterns, mode 2 * site + spin, products of creation operators in this order."""
    n = cell.n
    one = lambda k, s: np.array([sum(1 << (2 * i + s) for i in c) for c in combinations(range(n), k)], np.int64)
    st = (one(up, 0)[:, None] | one(dn, 1)[None]).ravel()
    both = popcount(st & (st >> 1) & int("01" * n, 2))
    if kind == "tj": st = st[both == 0]
    st = np.sort(st)
    occ = lambda x, m: (x >> m) & 1
    diag, I, J, V = np.zeros(len(st)), [], [], []
    if kind == "hubbard": diag += par[0] * popcount(st & (st >> 1) & int("01" * n, 2))
    pairs = [((1, 0), 1.), ((0, 1), 1.)] + ([((1, 1), par[1]), ((1, -1), par[1])] if kind == "hubbard" and par[1:] and par[1] else [])
    for p, i in cell.ix.items():
        for d, t in pairs:
            j, g = cell.find((p[0] + d[0], p[1] + d[1]))
            for s in (0, 1):
                for a, b in ((2 * i + s, 2 * j + s), (2 * j + s, 2 * i + s)):      # c'_a c_b
                    k = np.nonzero((occ(st, b) == 1) & (occ(st, a) == 0))[0]
                    y = st[k] ^ (1 << a) ^ (1 << b)
                    lo, hi = min(a, b), max(a, b)
                    sign = 1 - 2 * (popcount(st[k] & ((1 << hi) - (1 << (lo + 1)))) % 2)
                    at = np.minimum(np.searchsorted(st, y), len(st) - 1); good = st[at] == y
                    I.append(at[good]); J.append(k[good]); V.append(-t * g * sign[good])
            if kind == "tj" and par[0]:
                u = [occ(st, 2 * x) for x in (i, j)]; v = [occ(st, 2 * x + 1) for x in (i, j)]
                diag += par[0] * ((u[0] - v[0]) * (u[1] - v[1]) - (u[0] + v[0]) * (u[1] + v[1])) / 4.
                k = np.nonzero(((u[0] & v[1]) | (v[0] & u[1])) == 1)[0]              # S+ S-: exchange of opposite spins
                y = st[k] ^ (3 << (2 * i)) ^ (3 << (2 * j))
                I.append(np.searchsorted(st, y)); J.append(k); V.append(np.full(len(k), par[0] / 2))
    H = sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(len(st),) * 2) + sp.diags(diag)
    assert abs(H - H.T).max() < 1e-12
    w, v = sla.eigsh(H, k=6, which="SA", tol=1e-12) if len(st) > 400 else np.linalg.eigh(H.toarray())
    o = np.argsort(w); w, v = w[o], v[:, o]
    return w[0], st, v[:, w < w[0] + 1e-7]


def marginal(cell, lat, kind, P, st, psi):
    """Average over all translations and point operations, ground states and spin rotations, in the path basis."""
    n, N = len(P), cell.n
    B = vectors(n, kind); R = paths(n, kind)
    B = {S: np.array([B[p] for p in v]) for S, v in R.p.items()}
    rho, count = {S: np.zeros((k, k)) for S, k in R.dim.items()}, 0
    for M, _ in lat.ops:
        for t in cell.ix:
            im = [cell.find((M[0][0] * p[0] + M[0][1] * p[1] + t[0], M[1][0] * p[0] + M[1][1] * p[1] + t[1])) for p in P]
            sites = [i for i, _ in im]; assert len(set(sites)) == n
            order = [2 * i + s for i in sites + [i for i in range(N) if i not in sites] for s in (0, 1)]        # new order of the modes
            occ = np.array([(st >> m) & 1 for m in order])
            pos = np.array(order)
            inv = np.zeros(len(st), np.int64)
            for a in range(2 * N):
                for b in range(a + 1, 2 * N):
                    if pos[a] > pos[b]: inv += occ[a] * occ[b]
            sign = 1 - 2 * (inv % 2)
            for k, (_, g) in enumerate(im):
                if g < 0: sign = sign * (1 - 2 * ((occ[2 * k] + occ[2 * k + 1]) % 2))
            head = sum(occ[k] << (2 * n - 1 - k) for k in range(2 * n))
            tail = sum(occ[k] << (2 * N - 1 - k) for k in range(2 * n, 2 * N))
            _, tail = np.unique(tail, return_inverse=True)
            for g in range(psi.shape[1]):
                A = np.zeros((4 ** n, tail.max() + 1)); A[head, tail] = sign * psi[:, g]
                for S, b in B.items():
                    x = np.tensordot(b, A, (2, 0))
                    rho[S] += np.einsum("amt,bmt->ab", x, x) / (S[1] + 1)
                count += 1
    return {S: r / count for S, r in rho.items()}


def entropy(rho): return -sum((S[1] + 1) * float(sum(w * math.log(w) for w in np.linalg.eigvalsh(r) if w > 1e-14)) for S, r in rho.items())


def main(path, cases):
    cert = check.load(path)
    kind, *par = cert["model"]; par = [float(Fr(x)) for x in par]
    lat, model = getattr(models, kind)(*par)
    weights, apart = check.geometry(cert, lat)
    value, mu, _, _ = check.check(path)
    P, nA, R = cert["cluster"], len(cert["cluster"]) - len(cert["center"]), paths(len(cert["cluster"]), kind)
    terms = [t for (a, b), x in zip(cert["overlaps"], cert["X"]) for t in ((a, x, 1), (b, x, -1))]
    K = check.Exponent(lat, model, P, cert["center"], 1., 0., weights, terms).K                       # minus K, averaged over the symmetries of the cluster
    for (a, b, twist), up, dn in cases:
        t, cell = time.time(), Cell(a, b, twist)
        fits = any(check.embeds(lat, [a, b], s) for s in apart)
        E, st, psi = ground(cell, kind, par, up, dn)
        rho = marginal(cell, lat, kind, P, st, psi)
        norm = sum((S[1] + 1) * np.trace(r) for S, r in rho.items())
        mean = -sum((S[1] + 1) * np.sum(K[S] * rho[S]) for S in rho)
        S = entropy(rho) - entropy(lower(R, [], nA, rho))
        n = (up + dn) / cell.n
        print(f"  cell {a} {b} twist {twist} electrons {up}+{dn}: E/V {E / cell.n:.9f}  tr K rho {mean:.9f}  trace {norm:.9f}  S(c|A) {S:.4f}  floor {value + mu * n:.6f}"
              f"  {'fits' if fits else 'cluster does not fit'}  {'ok' if abs(mean - E / cell.n) < 1e-8 and (not fits or (S > -1e-9 and value + mu * n < E / cell.n)) else 'WRONG'}  ({psi.shape[1]} states, {time.time() - t:.0f} s)", flush=True)


SMALL = {"tj": [(((3, 1), (-1, 3), (1, 1)), 4, 4), (((3, 1), (-1, 3), (1, 1)), 4, 5), (((3, 0), (0, 3), (1, 1)), 4, 4), (((3, 0), (0, 3), (-1, 1)), 4, 4), (((3, 0), (0, 4), (1, -1)), 5, 5)],
         "hubbard": [(((3, 0), (0, 3), (1, 1)), 4, 4), (((3, 0), (0, 3), (-1, 1)), 4, 4), (((3, 0), (0, 3), (1, -1)), 3, 4), (((3, 1), (-1, 3), (1, 1)), 4, 4)]}
if __name__ == "__main__":
    for path in sys.argv[1:]: main(path, SMALL[check.load(path)["model"][0]])
