"""Jastrow parameter classes for the 4x16 PO cylinder and stochastic-reconfiguration optimization."""
import numpy as np, sys, json, os, time
import host, sampler as S
from hub import bonds, adjacency

def classes(lx=4, ly=16):
    n = lx * ly
    x, y = np.divmod(np.arange(n), ly)
    # classes: (dx around the periodic 4-direction, dy, and endpoint class along open direction)
    keys = {}
    C = np.zeros((n, n), np.int64)
    for i in range(n):
        for j in range(n):
            if i == j:
                C[i, j] = -1; continue
            dx = abs(x[i] - x[j]); dx = min(dx, lx - dx)
            dy = y[j] - y[i]
            # reflection symmetry y -> ly-1-y: map so that the pair is canonical
            a, b = (y[i], y[j])
            e = min(min(a, b), ly - 1 - max(a, b))   # distance of the pair from the nearer end (coarse)
            key = (dx, abs(dy), min(e, 3))
            if key not in keys: keys[key] = len(keys)
            C[i, j] = keys[key]
    return C, len(keys)

def mats(theta, C, nc):
    g = theta[0]
    vc = np.zeros(nc); vs = np.zeros(nc)
    vc[:] = theta[1:1 + nc]; vs[:] = theta[1 + nc:1 + 2 * nc]
    Vc = np.where(C >= 0, vc[np.maximum(C, 0)], 0.0); Vs = np.where(C >= 0, vs[np.maximum(C, 0)], 0.0)
    return g, np.ascontiguousarray(Vc), np.ascontiguousarray(Vs)

def features(ou, od, C, nc, n=64):
    """O matrix: derivatives of log psi wrt [g, vc classes, vs classes]"""
    ns = len(ou); O = np.zeros((ns, 1 + 2 * nc))
    bits = ((np.arange(n)[None, :][:, :, None] ) )
    for s in range(ns):
        up = int(ou[s]); dn = int(od[s])
        nu = np.array([(up >> i) & 1 for i in range(n)]); nd = np.array([(dn >> i) & 1 for i in range(n)])
        nt = nu + nd; st = nu - nd
        O[s, 0] = np.sum(nu * nd)
        iu, ju = np.triu_indices(n, 1)
        cc = C[iu, ju]
        np.add.at(O[s, 1:1 + nc], cc, (nt[iu] * nt[ju]))
        np.add.at(O[s, 1 + nc:], cc, (st[iu] * st[ju]))
    return O
