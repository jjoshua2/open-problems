"""Write a search result as a certificate: rational bond weights, operators X as 16-bit integers times a power of two, and
(for at most 15 sites) L in steps of 2^-16."""
import json, lzma, math, os
from fractions import Fraction as Fr
import numpy as np


def step_of(X): return 2.0 ** math.ceil(math.log2(max(max(float(np.abs(x).max()) for x in X.values()), 1e-9) / 32000))


def round_X(p):
    """Put X on the grid of the certificate, so that L can still be adapted to the rounded X."""
    p.X = [{q: (np.rint((x.astype(float) + x.T) / 2 / step_of(X)) * step_of(X)).astype(p.dt) for q, x in X.items()} for X in p.X]


def export(p, name, cells, path):
    """p: solved Problem; name: lattice name for lattices.get; cells: rows of translations, in units of the lattice's own."""
    lat, need = p.lat, {}
    for b in lat.basis:
        for q, J in lat.around(b): k = lat.class_key(b, q); need[k] = need.get(k, 0) + J / (2 * len(lat.basis))
    W, left = [[] for _ in p.C], dict(need)
    rows = [(i, a, b, lat.class_key(a, b), x) for i, a, b, x in p.weights]
    last = {k: n for n, (_, _, _, k, _) in enumerate(rows)}
    for n, (i, a, b, k, x) in enumerate(rows):
        y = left[k] if last[k] == n else Fr(round(x * 2 ** 30), 2 ** 30)
        left[k] -= y
        W[i].append([a, b, str(y)])
    steps, val = [], []
    for X in p.X:
        step = step_of(X)
        steps.append(step)
        for q in sorted(X):
            x = np.rint((X[q].astype(float) + X[q].T) / 2 / step).astype(np.int16)
            val.append(x[np.tril_indices(len(x))])
    raw = np.concatenate(val).view(np.uint16)
    data = lzma.compress(np.concatenate([(raw & 255).astype(np.uint8), (raw >> 8).astype(np.uint8)]).tobytes(), preset=6)
    head = dict(lattice=name, clusters=[[c.A + c.c, c.c] for c in p.C], T=[math.exp(x) for x in p.lt],
                overlaps=[[i, j, list(R), [m[x] for x in R]] for i, j, R, m in p.overlaps], weights=W, steps=steps, cells=cells)
    more = {}
    if len(p.C) == 1 and p.C[0].n <= 15:
        val = np.concatenate([np.rint(p.L[0][q].astype(float)[np.tril_indices(len(p.L[0][q]))] * 2 ** 16).astype(np.int32) for q in sorted(p.L[0])]).view(np.uint32)
        more["L"] = np.frombuffer(lzma.compress(np.concatenate([(val >> 8 * b & 255).astype(np.uint8) for b in range(4)]).tobytes(), preset=6), np.uint8)
    np.savez(path, head=np.array(json.dumps(head)), data=np.frombuffer(data, np.uint8), **more)
    return os.path.getsize(path)
