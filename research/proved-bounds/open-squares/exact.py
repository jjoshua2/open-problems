"""Exact ground-state energies of small cells (Lanczos), used to test the inequalities and the floors.

    python3 exact.py 4 6 0        open width 4, 6 columns, J2 = 0 (24 sites: 4 minutes)
"""
import ctypes
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from relax import library


def bonds(W, M, J2, open_x=True, open_y=True):
    """Bonds (site, site, J) of W x M sites, J1 = 1, each direction open or periodic."""
    out = {}
    for x in range(W):
        for y in range(M):
            for dx, dy, J in ((1, 0, 1), (0, 1, 1), (1, 1, J2), (1, -1, J2)):
                u, v = x + dx, y + dy
                if (open_x and not 0 <= u < W) or (open_y and not 0 <= v < M) or not J:
                    continue
                k = tuple(sorted((x + W * y, u % W + W * (v % M))))
                out[k] = out.get(k, 0) + J
    return [(a, b, J) for (a, b), J in out.items()]


def energy(n, bonds, steps=150):
    lib = library("exact")
    lib.lowest.restype = ctypes.c_double
    a, b = (np.array([x[i] for x in bonds], dtype=np.int32) for i in (0, 1))
    J = np.array([x[2] for x in bonds], dtype=float)
    al, be = np.zeros(steps), np.zeros(steps)
    p = lambda x: x.ctypes.data_as(ctypes.c_void_p)
    m = int(lib.lowest(n, len(J), p(a), p(b), p(J), steps, p(al), p(be)))
    return eigh_tridiagonal(al[:m], be[:m - 1], eigvals_only=True, select="i", select_range=(0, 0))[0]


if __name__ == "__main__":
    W, M, J2 = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    print("open", energy(W * M, bonds(W, M, J2)), "ring of", M, energy(W * M, bonds(W, M, J2, True, False)))
