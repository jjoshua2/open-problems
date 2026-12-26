"""Plan per-bond ranks using adjacent projected coefficient costs."""

import csv
import itertools
import json
import os
import sys
from pathlib import Path

import numpy as np


def coefficient_matrix(left, right):
    """Entry (j-1,i-1) stores projected site size for prefix lengths i and j."""
    nl, sl = np.asarray([(n, s) for _, n, s in left], np.int32).T
    nr, sr = np.asarray([(n, s) for _, n, s in right], np.int32).T
    delta = nr[:, None] - nl[None, :]
    # Rows index the new cut, columns the old cut. Parity is fixed by charge.
    pairs = np.minimum(sr[:, None], sl[None, :]) + 1
    pairs *= np.where(delta == 1, 2, ((delta == 0) | (delta == 2)).astype(np.int32))
    return pairs.cumsum(axis=1, dtype=np.int64).cumsum(axis=0)


def costs(data):
    return [coefficient_matrix(a, b) for a, b in itertools.pairwise(data)]


def tails(data):
    return [
        np.r_[np.cumsum([x[0] for x in row[:0:-1]], dtype=float)[::-1], 0.0]
        for row in data
    ]


def evaluate(profile, w, c):
    if len(profile) != len(w) or len(c) + 1 != len(w):
        raise ValueError("wrong chain")
    if not all(1 <= r <= len(t) for r, t in zip(profile, w)):
        raise ValueError("rank outside source")
    loss = sum(row[r - 1] for r, row in zip(profile, w))
    size = sum(int(mat[j - 1, i - 1]) for mat, i, j in zip(c, profile, profile[1:]))
    return float(loss), size


def optimize(w, c, cap, lam):
    """Bellman recursion for sum of local tails plus lambda times total size."""
    if len(w[0]) != 1 or len(w[-1]) != 1 or cap < 1:
        raise ValueError("boundaries")
    prev = w[0]
    paths = []
    for t, mat in zip(w[1:], c, strict=True):
        scores = lam * mat[:cap, :cap] + prev[None, :]
        best = np.argmin(scores, axis=1)
        paths.append(best)
        prev = scores[np.arange(len(best)), best] + t[:cap]
    ranks = [1]
    for arc in paths[::-1]:
        ranks.append(int(arc[ranks[-1] - 1]) + 1)
    return ranks[::-1], float(prev[0])


def solve(w, c, cap, limit, baseline):
    """Bound the optimum for a storage ceiling, retaining the best feasible plan."""
    best = baseline
    loss, size = evaluate(best, w, c)
    if size > limit or max(best) > cap:
        raise ValueError("initial plan")
    lower = 0.0

    def probe(lam):
        nonlocal best, loss, size, lower
        rr, obj = optimize(w, c, cap, lam)
        x, y = evaluate(rr, w, c)
        if not np.isclose(obj, x + lam * y, rtol=1e-11, atol=1e-17):
            raise ValueError("cost mismatch")
        lower = max(lower, obj - lam * limit)
        if y <= limit and x < loss:
            best, loss, size = rr, x, y
        return y

    lo, hi = 0.0, max(1.0e-20, loss / limit)
    if probe(0.0) > limit:
        for _ in range(100):
            if probe(hi) <= limit:
                break
            hi *= 2
        else:
            raise ValueError("no feasible multiplier")
        for _ in range(35):
            mid = (lo + hi) * 0.5
            if probe(mid) > limit:
                lo = mid
            else:
                hi = mid
    if lower > loss + 1e-15:
        raise ValueError("inconsistent dual bound")
    return best, {
        "lower": float(lower),
        "loss": loss,
        "cost": size,
        "limit": limit,
        "cap": cap,
        "lambda_lo": lo,
        "lambda_hi": hi,
    }


def spectrum(tensors):
    from cuts import extract, suffixes
    from spin_check import add

    suffix = suffixes(tensors)
    left = {(0, 0): np.ones((1, 1))}
    out = [[(1.0, 0, 0)]]
    for i, table in enumerate(tensors[:-1], 1):
        step = {}
        for (n, z, p, q), m in table.items():
            if (n, z) in left:
                add(step, (n + p, z + q), m.T @ left[n, z] @ m)
        left = step
        out.append(extract(left, suffix[i])[0])
    out.append([(1.0, len(tensors), 0)])
    return out


def experiment(folder, tag, budget):
    from overlap import load

    x = load(folder, tag)
    data = spectrum(x)
    c, w = costs(data), tails(data)
    total = evaluate(list(map(len, data)), w, c)[1]
    if total != sum(m.size for t in x for m in t.values()):
        raise ValueError("source storage")
    with (folder / "caps.csv").open() as f:
        rows = list(csv.DictReader(f))
    base = [1] + [int(row["A" + budget]) for row in rows] + [1]
    loss, size = evaluate(base, w, c)
    if abs(loss - sum(float(row["adaptive_loss"]) for row in rows)) > 1e-13:
        raise ValueError("tail mismatch")
    if budget == "320":
        flat = json.loads((folder / "F320.json").read_text())
        if tag != "P320" or flat["tag"] != "F320":
            raise ValueError("need matched flat control")
        limit = 99 * flat["sz_coefficients"] // 100
        # Use a feasible uniform starting point for the search.
        initial = [min(280, len(s)) for s in data]
        plan, record = solve(w, c, 320, limit, initial)
        record.update(flat_measured=flat["sz_coefficients"])
    else:
        plan, record = solve(w, c, max(base), size, base)
    record.update(
        source=tag, source_coefficients=total, greedy_loss=loss, greedy_cost=size
    )
    print(json.dumps(record), flush=True)
    (folder / "dp.json").write_text(json.dumps(record, indent=2) + "\n")
    with (folder / "sector_caps.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["cut", "C" + budget])
        writer.writerows(enumerate(plan[1:-1], 1))


if __name__ == "__main__":
    experiment(Path(os.environ["MPSDIR"]), sys.argv[1], sys.argv[2])
