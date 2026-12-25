"""Compares energy, stationarity and all Gram blocks with the exact ground state of a small cell (up to 16 sites).

    python3 check_exact.py 4 4 1 1 3.05        W P, closed directions, field
"""
import sys
import relax          # first: it sets the number of threads
import numpy as np
import scipy.sparse.linalg as sla


def ground(lat, h):
    s = np.arange(1 << lat.n, dtype=np.int64)
    diag = -sum(1.0 - 2 * ((s >> a ^ s >> b) & 1) for a, b in lat.bonds)
    H = sla.LinearOperator((len(s),) * 2, matvec=lambda v: diag * v.ravel() - h * sum(v.ravel()[s ^ 1 << a] for a in range(lat.n)))
    e, v = sla.eigsh(H, k=1, which="SA", tol=1e-13)
    return e[0], v[:, 0], s


def moments(lat, keys, v, s):
    """Means of the strings; v is given in the Z basis, the strings live in the X basis."""
    w = v.reshape((2,) * lat.n)
    for a in range(lat.n):
        w = np.stack([w.take(0, a) + w.take(1, a), w.take(0, a) - w.take(1, a)], axis=a) / 2**.5
    w = w.ravel()
    out = np.empty(len(keys))
    for i, (hi, _, lo, _) in enumerate(keys.astype(np.int64)):
        t = s[(s & (hi | lo)) == lo]          # right state: l where the string has n or -, r where it has +
        out[i] = np.dot(w[t ^ hi], w[t])
    return out


if __name__ == "__main__":
    W, P, a, b = map(int, sys.argv[1:5])
    h = float(sys.argv[5])
    lat = relax.Lattice(W, P, (bool(a), bool(b)))
    T = relax.chosen(lat, log=lambda *a, **k: None)
    R = relax.Relaxation(T, h)
    e, v, s = ground(lat, h)
    y = moments(lat, T.masks(), v, s)
    print("energy per site", e / lat.n, "from moments", R.c @ y, " largest |<[H,A]>|", abs(R.B @ y).max(), "of", R.B.shape[0])
    print("largest mean / allowed size", (abs(y) / T.sizes(h)).max() if a and b else "only for tori")
    for b, G in zip(R.blocks, R.blocks_of(y)):
        print("kind", b.kind, b.n, "operators, least eigenvalue", min(np.linalg.eigvalsh((g + g.T) / 2)[0] for g in G),
              "asymmetry", max(abs(g - g.T).max() for g in G), "sizes", [len(g) for g in G])
    rng = np.random.default_rng(1)
    X = [[(lambda m: m + m.T)(rng.normal(size=g.shape)) for g in G] for G in R.blocks_of(y)]
    z = rng.normal(size=len(y))
    left = sum(w * np.sum(p * q) for ws, Pb, Qb in zip(R.weights, X, R.blocks_of(z)) for w, p, q in zip(ws, Pb, Qb))
    print("adjoint", left, R.moments_of(X) @ z)
