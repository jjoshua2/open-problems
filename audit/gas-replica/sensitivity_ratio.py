"""Sensitivity only. Resample paired starts as intact time series."""

import json
import sys
from pathlib import Path
import numpy as np
from qrec_verify import stats
from ratio_report import signed


def study(x, d, t):
    def metrics(a, b):
        f, g = [stats.ess(z.T) for z in (a, b)]
        return [g[k] / f[k] * t[0] / t[1] for k in ["ess_bulk", "ess_tail"]]

    n = x.shape[2]
    rng = np.random.default_rng(1363091)
    samples = np.stack(
        [metrics(*x[:, :, idx]) for idx in rng.integers(n, size=(1000, n))]
    )
    result = dict(
        bulk_tail_fixed_time=np.quantile(samples, [0.025, 0.5, 0.975], axis=0).tolist()
    )
    for tag, r, z in zip(["baseline", "change"], x, d):
        rbar, zbar = r.mean(0), z.mean(0)

        def corr(a, b):
            return np.corrcoef(a, b)[0, 1]

        changes = np.stack(
            [corr(np.delete(rbar, i), np.delete(zbar, i)) for i in range(n)]
        )
        # Descriptive within-chain covariation, distinct from between-start variation.
        result[tag] = dict(
            pearson=corr(rbar, zbar),
            within=corr((r - rbar).ravel(), (z - zbar).ravel()),
            deletion=[changes.min(), changes.max()],
            worst=list(map(int, np.unravel_index(abs(r - 1).argmax(), r.shape))),
        )
    return result


if __name__ == "__main__":
    name = sys.argv[1]
    if name == "ratio":
        from ratio_report import data

        _, f, _, t, _ = data()
        t = t.sum(1)
        d = np.load("spin.npz")["d"]
    else:
        from trajectory_report import data

        assert name == "trajectory"
        _, f, t, *_ = data()
        d = np.load("trajectory-extreme.npz")["d"]
    out = study(signed(f), d, t)
    print(out)
    Path(name + "-sensitivity.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
