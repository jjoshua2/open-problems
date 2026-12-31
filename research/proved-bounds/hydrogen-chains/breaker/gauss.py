"""Integrals of the chain from the closed formulas for s Gaussians (overlap, kinetic, nuclear, Boys function F0), own code, no pyscf, against pyscf's numbers in the orthogonalised orbitals.
Two sets of exponents and coefficients: with 10 digits as in the Basis Set Exchange, and as pyscf 2.15 stores them (8 or 9 digits), which is what the benchmark means.  python3 gauss.py"""
import sys, time
import numpy as np
from scipy.special import erf
import cellrun
B = {"sto6g": ([35.52322122, 6.513143725, 1.822142904, .6259552659, .2430767471, .1001124280], [.00916359628, .04936149294, .1685383049, .3705627997, .4164915298, .1303340841]),
     "sto3g": ([3.425250914, .6239137298, .1688554040], [.1543289673, .5353281423, .4446345422])}
PYSCF = {"sto6g": ([35.52322122, 6.513143725, 1.822142904, .625955266, .243076747, .100112428], B["sto6g"][1]),
         "sto3g": ([3.42525091, .62391373, .1688554], [.15432897, .53532814, .44463454])}
def F0(t): s = np.sqrt(np.maximum(t, 1e-30)); return np.where(t < 1e-14, 1., .5 * np.pi**.5 * erf(s) / s)
def ints(n, R, basis, table):
    a, c = map(np.array, table[basis]); c = c * (2 * a / np.pi)**.75; m = len(a); z = np.arange(n) * R
    p = a[:, None] + a[None]; mu = a[:, None] * a[None] / p; cc = c[:, None] * c[None]
    cc = cc / np.sum(cc * (np.pi / p)**1.5)                                                    # contracted function normalised
    i, j = np.triu_indices(n)
    d2 = (z[i] - z[j])**2; K = cc * np.exp(-mu * d2[:, None, None]); S = K * (np.pi / p)**1.5
    P = (a[:, None] * z[i][:, None, None] + a[None] * z[j][:, None, None]) / p
    s = S.sum((1, 2)); T = (S * mu * (3 - 2 * mu * d2[:, None, None])).sum((1, 2))
    V = -sum((K * 2 * np.pi / p * F0(p * (P - x)**2)).sum((1, 2)) for x in z)
    W = K.reshape(len(i), -1); Pf = P.reshape(len(i), -1); pf = np.broadcast_to(p, P.shape).reshape(len(i), -1)
    keep = [np.nonzero((abs(w) > 1e-20) | (np.arange(len(w)) == abs(w).argmax()))[0] for w in W]          # never empty: reduceat needs one term per pair
    start = np.concatenate([[0], np.cumsum([len(k) for k in keep])]); w = np.concatenate([x[k] for x, k in zip(W, keep)]); Q = np.concatenate([x[k] for x, k in zip(Pf, keep)]); q = np.concatenate([x[k] for x, k in zip(pf, keep)])
    G = np.empty((len(i),) * 2)
    for t in range(len(i)):
        lo = start[t]; x = slice(start[t], start[t + 1])
        M = q[x][:, None] * q[lo:][None]; su = q[x][:, None] + q[lo:][None]
        v = (w[x][:, None] * w[lo:][None] * 2 * np.pi**2.5 / (M * np.sqrt(su)) * F0(M / su * (Q[x][:, None] - Q[lo:][None])**2)).sum(0)
        G[t, t:] = G[t:, t] = np.add.reduceat(v, start[t:-1] - lo)
    at = np.empty((n, n), int); at[i, j] = at[j, i] = np.arange(len(i))
    return s[at], T[at] + V[at], G[at][:, :, at]
for name in ("chain_16_O_R1.5117808996520496_sto3g", "chain_22_O_R1.8_sto6g", "chain_30_O_R1_sto6g", "chain_30_O_R3.6_sto6g"):
    t = time.time(); _, no, _, R, b = name.split("_"); n = int(no)
    _, e0, h1, g1 = cellrun.integrals(name); out = []
    for table in (PYSCF, B) if n < 30 else (PYSCF,):
        S, h, g = ints(n, float(R[1:]), b, table)
        w, U = np.linalg.eigh(S); X = (U / np.sqrt(w)) @ U.T; h = X.T @ h @ X
        for _ in range(4): g = np.tensordot(g, X, (0, 0))
        out.append(f"h {abs(h - h1).max():.1e} (pq|rs) {abs(g - g1).max():.1e}")
    print(f"{name}: closed formulas - pyscf, orthogonalised; with pyscf's constants {out[0]}" + (f"; with 10-digit constants {out[1]}" if len(out) > 1 else "") + f"   ({time.time() - t:.0f} s)", flush=True)
