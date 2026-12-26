"""Research only. Independent Born draws from a real 102-site Sz MPS.
The conditional law is exact in exact arithmetic. Computation uses float64.
Output x is ordered down occupations then up occupations, as in configs.py.
"""

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np

from spin_check import add, blocks, load_sz


def draw(state, count, seed):
    if count <= 0:
        raise ValueError("count must be positive")
    n = len(state.tensors)
    tensors = [blocks(t, i, n) for i, t in enumerate(state.tensors)]
    # G_i(L) sums all suffix outer products at bond i in sector L.
    grams = [{} for _ in range(n)] + [{(n, 0): np.ones((1, 1))}]
    for i in reversed(range(n)):
        for (N, z, p, q), A in tensors[i].items():
            G = grams[i + 1].get((N + p, z + q))
            if G is not None:
                add(grams[i], (N, z), A @ G @ A.T)
    norm = float(grams[0][0, 0].item())
    assert abs(norm - 1) < 2e-8
    x = np.zeros((count, 2 * n), np.int8)
    logp = np.zeros(count)
    rng = np.random.default_rng(seed)
    # Keep rows grouped by prefix sector. Each row has its own prefix vector.
    batch = {(0, 0): [(np.arange(count), np.ones((count, 1)))]}
    for i, tensor in enumerate(tensors):
        nxt = {}
        for (N, z), portions in batch.items():
            ids, v = [np.concatenate(a) for a in zip(*portions)]
            choices, masses = [], []
            for p, q in ((0, 0), (1, 1), (1, -1), (2, 0)):
                right = N + p, z + q
                A = tensor.get((N, z, p, q))
                if A is None or right not in grams[i + 1]:
                    continue
                u = v @ A
                choices.append((p, q, right, u))
                masses.append(((u @ grams[i + 1][right]) * u).sum(axis=1))
            weights = np.array(masses)
            total = weights.sum(axis=0)
            assert np.isfinite(total).all() and (total > 0).all()
            assert (weights >= -1e-13 * total).all()
            weights = np.maximum(weights, 0)
            cdf = weights.cumsum(axis=0)
            cut = rng.random(len(ids)) * cdf[-1]
            pick = (cdf <= cut).sum(axis=0)
            assert (pick < len(choices)).all()
            for j, (p, q, right, u) in enumerate(choices):
                take = pick == j
                if not take.any():
                    continue
                rows = ids[take]
                x[rows, i], x[rows, n + i] = (p - q) // 2, (p + q) // 2
                logp[rows] += np.log(weights[j, take] / cdf[-1, take])
                nxt.setdefault(right, []).append((rows, u[take]))
        batch = nxt
    assert set(batch) == {(n, 0)}
    assert (x.reshape(count, 2, n).sum(axis=2) == n // 2).all()
    # Independent contraction in reverse order, using only returned occupations.
    direct = np.empty(count)
    for j, row in enumerate(x):
        N, z, w = n, 0, np.ones(1)
        for i in reversed(range(n)):
            dn, up = int(row[i]), int(row[n + i])
            p, q = up + dn, up - dn
            N, z = N - p, z - q
            w = tensors[i][N, z, p, q] @ w
        assert (N, z) == (0, 0) and w.shape == (1,) and w[0] != 0
        direct[j] = 2 * np.log(abs(w[0])) - np.log(norm)
    error = float(np.abs(np.expm1(logp - direct)).max())
    assert error < 1e-9, error
    return x, logp, dict(norm_squared=norm, max_relative_probability_error=error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("tag")
    p.add_argument("--count", type=int, default=1024)
    p.add_argument("--seed", type=int, default=1947)
    p.add_argument("--out", type=Path, help="Optional NPZ containing x and logp")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        dim, state = load_sz(args.directory, args.tag, Path(tmp))
        x, logp, report = draw(state, args.count, args.seed)
        if args.out:
            np.savez(args.out, x=x, logp=logp)
        print(
            json.dumps(
                dict(
                    tag=args.tag,
                    su2_dim=dim,
                    draws=len(x),
                    seed=args.seed,
                    unique=len(np.unique(x, axis=0)),
                    **report,
                ),
                indent=2,
            )
        )
