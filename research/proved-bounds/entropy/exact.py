"""Exact test on small periodic cells: ground state by Lanczos, its marginal on the cluster averaged over all orientations and
translations, then the steps of the proof one by one: tr K rho = E0/N, S(c|A) >= 0, floor <= E0/N.
usage: python3 exact.py NAME ...   (names in CASES; cells of 14 to 20 sites, clusters of 4 to 7)"""
import math, sys
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
import check, export, lattices
from paths import paths
from search import Problem

CASES = {                                                                  # skew cells: they keep only translations and the inversion
    "chain": ("chain", [(i,) for i in range(7)], [(6,)], [[14]]),
    "kagome": ("kagome", [(1, 0), (1, -1), (2, -1), (3, -1), (3, -2)], [(1, 0)], [[3, 0], [1, 2]]),
    "shuriken": ("shuriken", [(0, -2), (-1, -3), (1, -3), (2, -4), (1, -5)], [(0, -2)], [[3, 0], [1, 1]]),
    "shastry": ("shastry:7/10", [(0, 0), (1, 1), (0, 1), (1, 2), (2, 1), (-1, 2)], [(0, 0), (1, 1)], [[5, 0], [2, 1]]),
    "honeycomb": ("honeycomb", [(1, 0), (2, 0), (0, 1), (1, -1), (-1, 1), (0, -1), (-1, 0)], [(1, 0), (2, 0)], [[3, 0], [0, 3]]),
    "honeycomb2": ("honeycomb:1/5", [(1, 0), (2, 0), (0, 1), (1, -1), (-1, 1), (0, -1), (-1, 0)], [(1, 0), (2, 0)], [[3, 0], [0, 3]]),
    "pyrochlore": ("pyrochlore", [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (2, 2, 0), (2, 1, -1)], [(0, 0, 0)], [[1, 0, 1], [0, 1, 2], [0, 0, 5]]),
}


def coupled(n):
    """Columns: the states of highest M of every coupling path, S -> matrix (2^n, paths); the first spin is the highest bit."""
    st = {(0,): np.ones((1, 1))}                                          # path -> rows of M = -S..S in the space of the spins so far
    for _ in range(n):
        new = {}
        for p, V in st.items():
            j = p[-1] / 2
            for d in (1, -1):
                J = j + d / 2
                if J < 0: continue
                W = np.zeros((int(2 * J) + 1, V.shape[1] * 2))
                for a in range(len(W)):
                    M = -J + a
                    for up in (0, 1):                                     # last bit 1 means spin up
                        m = M - (up - .5); i = round(m + j)
                        if not 0 <= i < len(V): continue
                        if d == 1: cg = math.sqrt((j + (up * 2 - 1) * M + .5) / (2 * j + 1))
                        else: cg = (-1 if up else 1) * math.sqrt((j - (up * 2 - 1) * M + .5) / (2 * j + 1))
                        W[a, up::2] += cg * V[i]
                new[p + (int(2 * J),)] = W
        st = new
    return st


def ground(N, bonds):
    m = N // 2
    st = np.array([s for s in range(1 << N) if s.bit_count() == m], np.int64)
    at = np.full(1 << N, -1, np.int32); at[st] = np.arange(len(st))
    ex = []
    dia = np.zeros(len(st))
    for a, b, J in bonds:
        k = np.flatnonzero(((st >> a) ^ (st >> b)) & 1); dia += J / 4; dia[k] -= J / 2
        ex.append((J / 2, k.astype(np.int32), at[st[k] ^ ((1 << a) | (1 << b))]))
    def mat(v):
        v = v.ravel(); o = dia * v
        for J, k, t in ex: o[k] += J * v[t]
        return o
    e, v = eigsh(LinearOperator((len(st),) * 2, matvec=mat, dtype=float), k=1, which="SA", tol=1e-9)
    psi = np.zeros(1 << N); psi[st] = v[:, 0]
    return e[0], psi


def test(name):
    lattice, P, c, cell = CASES[name]
    lat = lattices.get(lattice)
    A = [p for p in P if p not in c]; P = A + c
    p = Problem(lat, [(P, c)], level=3, log=None); p.start(.1); p.run(20, maxit=60, log=None, clip=1e-9, tol=1e-8)
    export.export(p, lattice, [cell], "/tmp/exact.npz")
    floor, cells = check.check("/tmp/exact.npz", log=lambda *a, **k: None)
    fits = len(cells) == 1
    cert = check.load("/tmp/exact.npz"); _, H, _ = check.geometry(cert)
    P, c = cert["clusters"][0]
    # sites of the cell
    d = lat.d; D = lattices.det([list(r) for r in cell])
    cof = [[(-1) ** (i + j) * (lattices.det([[cell[a][b] for b in range(d) if b != j] for a in range(d) if a != i]) if d > 1 else 1) for j in range(d)] for i in range(d)]
    def site(q):
        co, b = lat.cell(q)
        f = [sum(x * y for x, y in zip(co, r)) % D for r in cof]          # co modulo the cell, as fractions of D
        return b, tuple(f)
    sites = {}
    near = lat.sites(7 if d < 3 else 3)
    for q in near: sites.setdefault(site(q), len(sites))
    N = len(sites); assert N == abs(D) * len(lat.basis), (N, D)
    bonds = []
    reps = {}
    for q in near: reps.setdefault(site(q), q)
    for s, q in reps.items():
        for r, J in lat.around(q): bonds.append((sites[s], sites[site(r)], float(J) / 2))
    E, psi = ground(N, bonds)
    # averaged marginal
    n = len(P); rho = np.zeros((1 << n,) * 2); count = 0
    psi = psi.reshape((2,) * N)                                           # axis k is bit N-1-k
    shifts = {}
    for s, q in reps.items():
        if s[0] == 0: shifts[s] = lattices.sub(q, lat.basis[0])
    for op in lat.ops:
        for t in shifts.values():
            idx = [sites[site(lattices.add(lat.act(op, x), t))] for x in P]
            assert len(set(idx)) == n
            ax = [N - 1 - i for i in idx]
            v = np.transpose(psi, ax + [i for i in range(N) if i not in ax]).reshape(1 << n, -1); rho += v @ v.T; count += 1
    rho /= count
    # K and the entropies in the basis of coupling paths
    terms = [(R, x, 1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])] + [(Q, x, -1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])]
    K = check.Exponent(lat, P, c, 1., H[0], terms).K                      # T = 1: minus K
    st = coupled(n); R = {S: np.zeros((k, k)) for S, k in paths(n).dim.items()}
    for S, ps in paths(n).p.items():
        B = [st[q] for q in ps]
        for M in range(S + 1): V = np.array([b[M] for b in B]); R[S] += V @ rho @ V.T / (S + 1)
    KE = -sum((S + 1) * float((K[S] * R[S]).sum()) for S in R)
    ent = lambda r: -sum(x * math.log(x) for x in np.linalg.eigvalsh(r) if x > 1e-14)
    k = len(c); rA = rho.reshape(1 << (n - k), 1 << k, 1 << (n - k), 1 << k).trace(axis1=1, axis2=3)
    S = ent(rho) - ent(rA)
    print(f"{name}: {N} sites, cluster {n} sites, fits {fits}: E0/N = {E / N:.9f}  tr K rho = {KE:.9f}  S(c|A) = {S:.5f}  floor {floor:.7f}  ok {abs(KE - E / N) < 1e-7 and (S > 0 and floor < E / N or not fits)}", flush=True)


if __name__ == "__main__":
    for x in sys.argv[1:] or CASES: test(x)
