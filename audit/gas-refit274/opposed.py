"""Test Claude's 274-electron spin refit with fresh, opposite starts.

Adapted from screen.py at bc1ba144 with a fixed burn and a strict local build.
"""

import hashlib
import sys
from pathlib import Path
from time import monotonic

import jax
import numpy as np
import state
from engine import Engine

N, UP, RS, W = 274, 137, 50, 8
CELL = "fcc_274_P_137_137_50"
I = {
    "model": "HEG3D",
    "lattice": "fcc",
    "n_sites": N,
    "boundary": "P",
    "params": {"N_up": UP, "N_dn": UP, "rs": RS, "twist": "Gamma"},
}
i, j = np.triu_indices(N, 1)
same = (i < UP) == (j < UP)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def neighbours(cell, x):
    d = (x[i] - x[j]) / RS
    return cell.nearest(d, np)[1] < 4.0


def order(cell, x):
    return np.array(
        [np.where(same, -1, 1)[neighbours(cell, u)].sum() for u in x.reshape(-1, N, 3)]
    )


def oppose(cell, x, rng):
    # Only relabel spins at initialization. No greedy step enters the sampler.
    y = x.reshape(W, N, 3).copy()
    inv = np.linalg.inv(
        np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) * (cell.box[0] * RS / 2)
    )
    for w, u in enumerate(y):
        if w < W // 2:
            m = neighbours(cell, u)
            a = np.zeros((N, N), int)
            a[i[m], j[m]] = a[j[m], i[m]] = 1
            z = rng.permutation(np.where(np.arange(N) < UP, 1, -1))
            h = a @ z
            for k, l in rng.integers(N, size=(4000, 2)):
                if z[k] != z[l] and z[k] * h[k] + z[l] * h[l] + 2 * a[k, l] > 0:
                    h -= 2 * z[k] * a[k] + 2 * z[l] * a[l]
                    z[k], z[l] = z[l], z[k]
            assert np.array_equal(h, a @ z)
            up = z > 0
        else:
            f = (u @ inv)[:, rng.integers(3)]
            up = np.argsort(np.argsort((f - rng.random()) % 1)) < UP
        assert up.sum() == UP
        y[w] = np.concatenate([u[up], u[~up]])
    return y.reshape(W, -1)


def run(seed):
    assert 274501 <= seed <= 274504 and jax.config.x64_enabled
    start = monotonic()
    path = Path(CELL + ".npz")
    p = dict(np.load(path, allow_pickle=False))
    e = Engine(I, p, "double")
    rng = np.random.default_rng(seed)
    packaged = jax.jit(state.build(I))
    checks = []

    def parity(x):
        l, s, *_ = e.run(p, x)
        sg, lg = map(np.asarray, packaged(p, x))
        assert np.isfinite([l, lg]).all()
        np.testing.assert_array_equal(s, sg)
        gap = np.max(np.abs(l - lg))
        assert gap < 1e-6, gap
        checks.append(gap)

    def sample(x, t, b, drift):
        u, l, a = e.sample(p, x, t, b, rng.integers(2**62), drift=drift)
        assert np.isfinite(u).all() and np.isfinite(l).all() and 0 <= a <= 1
        return u, l, a

    def relax(x, ref=None):
        t = 1e-4 * RS**2
        todo = np.arange(W)
        for h in range(60):
            x[todo], l, a = sample(x[todo], t, 40, 0)
            t = min(t * np.exp(a - 0.4), 0.0011 * RS**2)
            if h >= 2:
                x[todo], l, _ = sample(x[todo], 0.009 * RS**2, 20, 1)
            if h == 5 and ref is None:
                ref = np.median(l)
            if ref is not None:
                todo = todo[l < ref - 40]
                if not len(todo):
                    return x, ref, h + 1
        raise RuntimeError("stalled launch")

    x = (rng.random((W, N, 3)) * e.cell.box * RS).reshape(W, -1)
    parity(x[:4])
    x, ref, first = relax(x)
    x = oppose(e.cell, x, rng)
    d0 = order(e.cell, x)
    assert min(d0[:4]) > max(d0[4:])
    x, _, second = relax(x, ref)
    parity(x[[0, 1, 4, 5]])
    tau = 0.009 * RS**2
    d = [order(e.cell, x)]
    print(seed, d0, d[0], first, second, checks, flush=True)
    ac, rows, positions = [], [], []
    aidx = np.arange(W)
    for k in range(96):
        x, _, a = sample(x, tau, 10, 1)
        x, l, b = sample(x, tau / 8, 5, 0)
        moved = 0
        for _ in range(40):
            u = rng.integers(UP, size=W)
            v = UP + rng.integers(UP, size=W)
            y = x.reshape(W, N, 3).copy()
            y[aidx, u], y[aidx, v] = y[aidx, v].copy(), y[aidx, u].copy()
            y = y.reshape(W, -1)
            ly = e.run(p, y)[0]
            assert np.isfinite(ly).all()
            take = np.log(rng.random(W)) < 2 * (ly - l)
            x[take] = y[take]
            l[take] = ly[take]
            moved += int(take.sum())
        d.append(order(e.cell, x))
        ac.append([a, b, moved / (40 * W), tau])
        if k < 64:
            tau *= np.exp(a - 0.6)
        else:
            en, lp, s, lap, g2 = e.energy(p, x)
            np.testing.assert_allclose(lp, l, rtol=0, atol=1e-7)
            assert np.isfinite([en, lp, s, lap, g2]).all() and (abs(s) == 1).all()
            scale = 5e5 / (N * RS**2)
            rows.append(
                np.stack([en * 1e6 / N, lp, s, -(lap + g2) * scale, g2 * scale], -1)
            )
            positions.append(x.copy())
        if (k + 1) % 8 == 0:
            if k == 95:
                parity(x[[0, 1, 4, 5]])
            print(seed, k + 1, d[-1], round(monotonic() - start, 2), flush=True)
            np.savez_compressed(
                f"{seed}.npz",
                seed=seed,
                model=sha(path),
                binary=sha(e.lib._name),
                first=first,
                second=second,
                ref=ref,
                parity=checks,
                d0=d0,
                d=d,
                accept=ac,
                rows=rows,
                seconds=monotonic() - start,
                coords_hash=hashlib.sha256(np.asarray(positions).tobytes()).hexdigest(),
            )
            np.save(f"{seed}-positions.npy", positions)


if __name__ == "__main__":
    run(int(sys.argv[1]))
