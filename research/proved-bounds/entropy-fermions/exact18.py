"""Exact ground state energy of the t-J model on the square torus with 18 sites (rows (3,3), (3,-3)) against the certificates that fit it.
It is the smallest cell of the benchmark that holds the 8-site cluster; with 2 holes there are 1.97 million states.

usage: python3 exact18.py HOLES certificates/tj04_box8.npz"""
import sys, time
from fractions import Fraction as Fr
from itertools import combinations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import check
from exact import Cell


def energy(cell, J, holes):
    """Lowest energy with N_up = N_down.  Modes: all up modes by site, then all down modes by site; H = -t hop + J sum (S.S - n n / 4)."""
    n, k = cell.n, (cell.n - holes) // 2
    st = np.sort(np.array([(sum(1 << i for i in u) << n) | sum(1 << i for i in d) for u in combinations(range(n), k)
                           for d in combinations([i for i in range(n) if i not in u], k)], np.int64))
    up, dn = st >> n, st & ((1 << n) - 1)
    odd = lambda x, i, j: np.bitwise_count(x & ((1 << max(i, j)) - (2 << min(i, j)))) & 1                      # electrons between i and j
    diag, I, K, V = np.zeros(len(st)), [], [], []
    for p, i in cell.ix.items():
        for d in ((1, 0), (0, 1)):
            j, _ = cell.find((p[0] + d[0], p[1] + d[1]))
            flip = (1 << i) | (1 << j)
            a, b, c, e = up >> i & 1, up >> j & 1, dn >> i & 1, dn >> j & 1
            one = (a + b + c + e) == 1                                                                         # one electron, one hole: it hops
            for x, y, shift in ((a + b, up, n), (c + e, dn, 0)):
                q = np.nonzero(one & (x == 1))[0]
                I.append(np.searchsorted(st, st[q] ^ (flip << shift)).astype(np.int32)); K.append(q.astype(np.int32)); V.append(-1. + 2 * odd(y[q], i, j))
            q = np.nonzero(((a & e) | (b & c)) == 1)[0]                                                        # opposite spins: S.S - 1/4 = -1/2 and exchange
            diag[q] -= J / 2
            I.append(np.searchsorted(st, st[q] ^ (flip << n) ^ flip).astype(np.int32)); K.append(q.astype(np.int32))
            V.append(J / 2 * (-1. + 2 * (odd(up[q], i, j) ^ odd(dn[q], i, j))))
    I, K, V = np.concatenate(I), np.concatenate(K), np.concatenate(V)
    assert (st[I[::1000]] != st[K[::1000]]).all()
    H = sp.csr_matrix((V, (I, K)), shape=(len(st),) * 2)
    x = np.random.default_rng(1).normal(size=len(st)); assert abs(H @ x - H.T @ x).max() < 1e-10
    H = H + sp.diags(diag)
    w, v = sla.eigsh(H, k=1, which="SA", tol=1e-9)
    return w[0], np.linalg.norm(H @ v[:, 0] - w[0] * v[:, 0]), len(st)


if __name__ == "__main__":
    t, holes = time.time(), int(sys.argv[1])
    cell = Cell((3, 3), (3, -3), (1, 1))
    for f in sys.argv[2:]:
        c = check.load(f); kind, J = c["model"]; assert kind == "tj"
        lat, _ = check.models.tj(float(Fr(J)))
        fit = any(check.embeds(lat, ((3, 3), (3, -3)), s) for s in check.geometry(c, lat)[1])
        E, r, m = energy(cell, float(Fr(J)), holes)
        value = check.check(f)[0]
        low = value + c["mu"] * (cell.n - holes) / cell.n
        print(f"{f}: 18 sites, {holes} holes, {m} states: E/V = {E / cell.n:.9f} (residual {r:.1e}), floor {low:.6f}, fits {fit}, {time.time() - t:.0f} s")
        assert not fit or low < E / cell.n
