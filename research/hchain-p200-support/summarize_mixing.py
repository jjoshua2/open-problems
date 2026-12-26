"""Summarize individual-chain snapshots. One endpoint test against held-out draws."""

import argparse
import csv
import sys

import numpy as np

METRICS = ["logabs", "double", "q2", "z2"]


def endpoint_test(x, y, seed=5223, draws=9999):
    """Max of four two-sample empirical CDF gaps. Use whole-row permutations."""
    n, m = len(x), len(y)
    pooled = np.vstack((x, y))
    ranks = []
    for col in pooled.T:
        order = col.argsort()
        # Only compare complete groups of ties.
        end = np.nonzero(np.r_[np.diff(col[order]) != 0, True])[0]
        ranks.append((order, end))

    def statistic(labels):
        best = np.zeros(len(labels), dtype=np.int32)
        for order, end in ranks:
            counts = labels[:, order].cumsum(axis=1, dtype=np.int32)[:, end]
            # Multiply |F_x - F_y| by n*m to compare exactly as integers.
            gap = np.abs((n + m) * counts - n * (end + 1))
            best = np.maximum(best, gap.max(axis=1))
        return best

    rng = np.random.default_rng(seed)
    labels = np.arange(n + m) < n
    obs = statistic(labels[None, :])[0]
    hits = 0
    for i in range(0, draws, 128):
        masks = np.broadcast_to(labels, (min(draws - i, 128), n + m))
        hits += np.count_nonzero(statistic(rng.permuted(masks, axis=1)) >= obs)
    return obs / (n * m), (hits + 1) / (draws + 1)


def describe(a):
    return [a.mean(), a.std(ddof=1) / np.sqrt(len(a)),
            *np.quantile(a, [0, 0.05, 0.5, 0.95, 1])]


def matrix(group):
    return np.array([[float(r[key]) for key in METRICS] for r in group])


def summarize(filename):
    with open(filename, newline="") as f:
        rows = list(csv.DictReader(f))
    ref = [r for r in rows if r["start"] == "iid"]
    assert [int(r["id"]) for r in ref] == list(range(256, 512))
    groups = {"iid": ref}
    times = sorted({int(r["sweeps"]) for r in rows})
    assert times == [0, 1, 2, 4, 8, 16, 32, 64, 128, 256]
    assert {r["quarters"] for r in rows if r["start"] != "iid"} == {"2"}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["start", "sweeps", "n", "off", "metric", "mean", "se",
                  "min", "p05", "median", "p95", "max", "born_corr0"])
    for origin in ["iid", "uniform", "born"]:
        for t in times if origin != "iid" else [0]:
            g = [r for r in rows if r["start"] == origin and int(r["sweeps"]) == t]
            if origin != "iid":
                assert len(g) * 2 * len(times) == len(rows) - len(ref)
                assert len(g) >= 2, "Need at least two chains per group"
                assert [int(r["id"]) for r in g] == list(range(len(g)))
            cols = dict(zip(METRICS, matrix(g).T, strict=True))
            if origin == "born" and t == 0:
                initial = cols
            if t > 0:
                cols["move_rate"] = np.array([int(r["accepted"]) for r in g]) / (102*t)
            if t == 256:
                groups[origin] = g
                if origin == "uniform":
                    first = np.array([int(r["first"]) for r in g])
                    if (first < 0).any():
                        raise ValueError("Some chains never entered structural support")
                    cols["first_step"] = first
            off = sum(int(r["off"]) for r in g)
            for metric, a in cols.items():
                corr = ""
                if (origin == "born" and t and metric in METRICS
                        and np.ptp(a) > 0 and np.ptp(initial[metric]) > 0):
                    corr = f"{np.corrcoef(initial[metric], a)[0, 1]:.9g}"
                out.writerow([origin, t, len(g), off, metric,
                              *(f"{v:.9g}" for v in describe(a)), corr])

    x, y = matrix(groups["uniform"]), matrix(groups["iid"])
    d, p = endpoint_test(x, y)
    print(f"256 sweeps uniform vs iid, max CDF gap {d:.8g}, "
          f"permutation p {p:.4f}", file=sys.stderr)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", help="stdout of mixing table.bin COUNT 256 2")
    summarize(parser.parse_args().csv)
