"""Geometry of Heisenberg/kagome-2r3x2r3-4x4_576_P: 4 x 4 copies of the 36-site 2sqrt3 x 2sqrt3 supercell."""
import numpy as np, itertools
s3 = np.sqrt(3.0)
a1 = np.array([2.0, 0.0]); a2 = np.array([1.0, s3])
basis = [a1 / 2, a2 / 2, (a1 + a2) / 2]
T1 = 2 * a1 + 2 * a2          # (6, 2 sqrt3), length 4 sqrt3 = 2 sqrt3 * Bravais spacing, 30 degrees from a1
T2 = -2 * a1 + 4 * a2        # (0, 4 sqrt3)
L1, L2 = 4 * T1, 4 * T2
Bm = np.stack([L1, L2], 1)
Binv = np.linalg.inv(Bm)

def frac(r):
    return Binv @ r

def key(r):
    f = frac(r); f = f - np.floor(f + 1e-9)
    return (round(f[0] * 1e6) % 10**6, round(f[1] * 1e6) % 10**6)

def build():
    sites = {}
    for m in range(-12, 24):
        for n in range(-12, 24):
            for s in range(3):
                r = m * a1 + n * a2 + basis[s]
                f = frac(r)
                if -1e-9 <= f[0] < 1 - 1e-9 and -1e-9 <= f[1] < 1 - 1e-9:
                    sites.setdefault(key(r), (r - np.floor(f[0] + 1e-9) * L1 - np.floor(f[1] + 1e-9) * L2, s, m, n))
    keys = sorted(sites)
    idx = {k: i for i, k in enumerate(keys)}
    pos = np.array([sites[k][0] for k in keys])
    return keys, idx, pos, sites

def bonds(keys, idx, pos):
    N = len(pos); out = []
    shifts = [i * L1 + j * L2 for i in (-1, 0, 1) for j in (-1, 0, 1)]
    for i in range(N):
        for j in range(N):
            for sh in shifts:
                d = pos[j] + sh - pos[i]
                if abs(np.linalg.norm(d) - 1.0) < 1e-6:
                    # directed bond i -> j with image shift; keep each undirected bond once
                    if (i < j) or (i == j and (sh[0] > 1e-9 or (abs(sh[0]) < 1e-9 and sh[1] > 1e-9))):
                        out.append((i, j, sh))
    return out

if __name__ == "__main__":
    keys, idx, pos, sites = build()
    print("sites", len(pos))
    b = bonds(keys, idx, pos)
    print("bonds", len(b))
    deg = np.zeros(len(pos), int)
    for i, j, sh in b:
        deg[i] += 1; deg[j] += 1
    print("degree", np.bincount(deg))
    print("T1", T1, "T2", T2, "cells per supercell", abs(np.linalg.det(np.stack([T1, T2]))) / abs(np.linalg.det(np.stack([a1, a2]))))
