"""Positivity of the numbers written by export1.py, by my own code (complex Hermitian matrices, no use of the author's checker).

    python3 spectrum.py stem.npz cells 14 16         least eigenvalue over ALL momenta of these cells (identity included at k = 0)
    python3 spectrum.py stem.npz cells 14x16         the same for a rectangle
    python3 spectrum.py stem.npz random 2000 [seed]  least eigenvalue at random real momenta, then downhill from the lowest ones
    python3 spectrum.py stem.npz grid 400            my version of the proof for all real momenta (comment in the last part)"""
import sys
import time
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
d = np.load(sys.argv[1])
unit, blocks = int(d["unit"]), int(d["blocks"])


class Block:
    def __init__(self, b):
        self.i, self.j, self.r, f = d[f"i{b}"], d[f"j{b}"], d[f"r{b}"], d[f"factor{b}"]
        g = 2.0**-44 / unit
        self.N = d[f"X{b}"] * g / (f[self.i] * f[self.j])[:, None]
        self.n = len(f)
        self.d = d[f"d{b}"] * g / f**2
        self.c = d[f"centre{b}"]
        self.kind = int(d[f"kind{b}"])
        self.lone = (d[f"lone{b}"] * g / f, float(d[f"x00{b}"]) * g) if f"lone{b}" in d.files else None

    def at(self, ks, lift=True, weight=None):
        """M(k) = sum_r N(r) e^(ikr) for real momenta ks (rows)."""
        N = self.N if weight is None else self.N * weight
        ph = np.exp(1j * (np.asarray(ks, float) @ self.r.T))
        half = ph @ N.T
        M = np.zeros((len(ks), self.n, self.n), complex)
        M[:, self.j, self.i] = half.conj()
        M[:, self.i, self.j] = half
        same = self.i == self.j
        assert abs(half[:, same].imag).max() < 1e-12
        if lift:
            M[:, range(self.n), range(self.n)] += self.d
        return M

    def least(self, ks):
        return np.concatenate([np.linalg.eigvalsh(self.at(ks[a:a + 64]))[:, 0] for a in range(0, len(ks), 64)])

    def zero(self):
        """Least eigenvalue at k = 0 with the identity as one more operator (its own entry scaled to one)."""
        M = self.at(np.zeros((1, 2)))[0].real
        if self.lone is None:
            return np.linalg.eigvalsh(M)[0]
        v, c = self.lone
        assert c > 0
        E = np.zeros((self.n + 1,) * 2)
        E[0, 0], E[0, 1:], E[1:, 0], E[1:, 1:] = 1, v / c**.5, v / c**.5, M
        return np.linalg.eigvalsh(E)[0]


B = [Block(b) for b in range(blocks)]
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[2] == "random" else 0)
for b in B:                                                    # the wedge is enough only if the point group acts: test it
    k = rng.uniform(-np.pi, np.pi, 2)
    w = np.linalg.eigvalsh(b.at([k, -k, [k[1], k[0]], [-k[0], k[1]], [k[0] + 2 * np.pi, k[1] - 4 * np.pi]]))
    print("block of", b.n, "kind", b.kind, "spectra at five images of a random momentum agree to %.1e, largest eigenvalue %.3f, live %d" %
          (abs(w - w[0]).max(), w.max(), (abs(b.at([k], False)[0]).max(0) > 0).sum()), flush=True)
if sys.argv[2] == "cells":
    for cell in sys.argv[3:]:
        L1, L2 = (list(map(int, cell.split("x"))) * 2)[:2]
        ks = np.array([(2 * np.pi * a / L1, 2 * np.pi * c / L2) for a in range(L1) for c in range(L2) if a <= L1 // 2])       # M(-k) = conj M(k)
        print(cell, len(ks), "momenta, least eigenvalue per block", [f"{b.least(ks).min():.2e}" for b in B], "k = 0 with identity",
              [f"{b.zero():.2e}" for b in B], flush=True)
elif sys.argv[2] == "random":
    m = int(sys.argv[3])
    for b in B:
        t = time.time(); n = m if b.n > 100 else 20 * m
        ks = rng.uniform(-np.pi, np.pi, (n, 2)); w = b.least(ks); o = np.argsort(w)
        low = []
        for k in ks[o[:6]]:
            r = minimize(lambda q: 1e6 * b.least(q[None])[0], k, method="Nelder-Mead", options=dict(maxfev=80 if b.n > 100 else 300, xatol=1e-7, fatol=1e-9,
                         initial_simplex=k + np.array([[0, 0], [.03, 0], [0, .03]])))
            low.append((r.fun / 1e6, tuple(np.round(r.x / 2 / np.pi, 4))))
        print("block of", b.n, "kind", b.kind, n, "random momenta: least %.3e" % w.min(), "after descent", [f"{a:.3e} at {k}" for a, k in sorted(low)[:3]], round(time.time() - t), "s", flush=True)
elif sys.argv[2] == "grid":
    N = int(sys.argv[3])
    for q, b in enumerate(B):
        # M_ij(k) with phases e^(ik(r + c_j - c_i)). Diagonal D from row norms of M_xx, then the largest eigenvalue of D^-1/2 M_xx D^-1/2 on a
        # grid of `fine` points per 2 pi (finer than the author's), made valid for all k by Ehlich-Zeller for degree 6.5 in each variable:
        # max |p| <= max over the grid |p| / cos^2(6.5 pi / fine). D is the same for all images of an operator, so M_yy <= top D too.
        # On a square of side h: p >= bilinear interpolation of the corners - h^2/8 (max p_xx + max p_yy). So M(k) >= h^2/4 top D on the grid is enough.
        t = time.time(); steps = N * (1 if b.n > 100 else 10 if b.kind else 3); fine = 64 if b.n > 100 else 160
        assert abs(b.r).max() == 6 and len(b.r) == 169
        rho = b.r[None, :, 0] + (b.c[b.j] - b.c[b.i])[:, None, 0]
        live = np.zeros(b.n, bool); used = (b.N != 0).any(1); live[b.i[used]] = live[b.j[used]] = True      # the others have M = d >= 0
        ks = np.array([(2 * np.pi * a / fine, 2 * np.pi * c / fine) for a in range(fine // 2 + 1) for c in range(fine // 2 + 1)])
        row = np.zeros(b.n)
        for a in range(0, len(ks), 64):
            row = np.maximum(row, np.linalg.norm(b.at(ks[a:a + 64], False, -rho**2), axis=2).max(0))
        D = np.maximum(row, 1e-3 * row.max())[d[f"to{q}"]].max(0)
        up = low = 0.0
        for a in range(0, len(ks), 64):
            w = np.linalg.eigvalsh(b.at(ks[a:a + 64], False, -rho**2) / np.sqrt(np.outer(D, D))); up, low = max(up, w.max()), max(low, -w.min())
        top = max(0, (up - low) / 2 + (up + low) / 2 / np.cos(6.5 * np.pi / fine)**2) * 1.0001
        need = (top * D * (2 * np.pi / steps)**2 / 4 + 5e-12)[live]
        place = np.cumsum(live) - 1; pair = live[b.i] & live[b.j]
        C = b.N[pair].reshape(-1, 13, 13); i, j, n = place[b.i[pair]], place[b.j[pair]], int(live.sum())
        x = np.arange(-6, 7); assert (b.r.reshape(13, 13, 2) == np.stack(np.meshgrid(x, x, indexing="ij"), 2)).all()
        bad = seen = 0; worst = 9; h = 2 * np.pi / steps; size = 64 if n > 100 else 1024
        for c in range(steps // 2 + 1):
            half = C @ np.exp(1j * h * ((c * x) % steps))                       # sum over y for k_y = c h
            for a in range(c, steps // 2 + 1, size):
                kx = np.arange(a, min(a + size, steps // 2 + 1))
                v = np.exp(1j * h * (np.outer(kx, x) % steps)) @ half.T
                M = np.zeros((len(kx), n, n), complex); M[:, j, i] = v.conj(); M[:, i, j] = v; M[:, range(n), range(n)] += b.d[live] - need; seen += len(kx)
                try:
                    if n < 5:
                        raise np.linalg.LinAlgError
                    np.linalg.cholesky(M)
                except np.linalg.LinAlgError:
                    w = np.linalg.eigvalsh(M)[:, 0]; bad += int((w <= 0).sum()); worst = min(worst, w.min())
        print("block of", b.n, "live", n, "kind", b.kind, "curvature factor %.4f, reserve up to %.3e," % (top, need.max()), seen, "grid points, not positive:", bad,
              "(least there %.2e)" % worst if worst < 9 else "", "k = 0 with identity %.2e" % b.zero(), round(time.time() - t), "s", flush=True)
