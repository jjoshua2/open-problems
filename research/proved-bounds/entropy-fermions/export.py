"""Write a search result as a certificate: rational weights, and the operators X as 16-bit integers times a power of two."""
import json, lzma, math, os
from fractions import Fraction as Fr
import numpy as np


def step_of(X, T):
    """Fine enough for 16 bits, but not finer than T / 60: the floor changes only in second order with X."""
    top = max(float(np.abs(x).max()) for x in X.values())
    return max(2.0 ** math.ceil(math.log2(max(top, 1e-9) / 32000)), 2.0 ** math.floor(math.log2(T / 60)))


def round_X(p):
    """Put X, T and mu on the grid of the certificate, so that L can still be adapted to them."""
    T = float(f"{math.exp(p.lt[0]):.4g}")
    p.lt, p.mu = [math.log(T)], float(f"{p.mu:.4f}")
    for k, X in enumerate(p.X):
        step = step_of(X, T)
        p.X[k] = {q: (np.rint((x.astype(float) + x.T) / 2 / step) * step).astype(p.dt) for q, x in X.items()}


def export(p, name, path):
    """p: solved Problem with rounded X; name: model and parameters as text, such as ["hubbard", "8", "-1/5"]."""
    lat, c, T = p.lat, p.C[0], float(f"{math.exp(p.lt[0]):.4g}")
    left = {(): Fr(1)}
    for b in lat.basis:
        for q, J in lat.around(b): k = lat.class_key(b, q); left[k] = left.get(k, 0) + J / 2
    rows = [(sites, lat.class_key(*sites) if len(sites) == 2 else (), x) for _, sites, x in p.weights]
    last, W = {k: n for n, (_, k, _) in enumerate(rows)}, []
    for n, (sites, k, x) in enumerate(rows):
        y = left[k] if last[k] == n else Fr(round(x * 2 ** 30), 2 ** 30)
        left[k] -= y
        W.append([sites, str(y)])
    steps, val = [], []
    for X in p.X:
        steps.append(step_of(X, T))
        for q in sorted(X):
            x = np.rint((X[q].astype(float) + X[q].T) / 2 / steps[-1]).astype(np.int16)
            val.append(x[np.tril_indices(len(x))])
    raw = np.concatenate(val).view(np.uint16)
    data = lzma.compress(np.concatenate([(raw & 255).astype(np.uint8), (raw >> 8).astype(np.uint8)]).tobytes(), preset=6)
    head = dict(model=name, n0=p.n0, cluster=c.A + c.c, center=c.c, T=T, mu=p.mu, overlaps=[[list(R), [m[x] for x in R]] for _, _, R, m in p.overlaps], weights=W, steps=steps)
    np.savez(path, head=np.array(json.dumps(head)), data=np.frombuffer(data, np.uint8))
    return os.path.getsize(path)
