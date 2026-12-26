"""Paired first entrance tests, including contraction at all proposed hits."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np


def logabs(rows, lookup, values):
    result = []
    for row in rows:
        q = z = 4
        v = np.ones(1)
        total = 0.0
        for site, a in zip(lookup, row, strict=True):
            offset, h, w = map(int, site[q, z, a])
            if h == 0 or w == 0:
                raise ArithmeticError("Missing path")
            v = v @ values[offset : offset + h * w].reshape(h, w)
            mx = np.max(np.abs(v))
            if not mx > 0:
                raise ArithmeticError("Vanishing physical amplitude")
            v /= mx
            total += np.log(mx)
            q += (-1, 0, 0, 1)[a]
            z += (0, 1, -1, 0)[a]
        if (q, z) != (4, 4) or v.shape != (1,):
            raise ValueError("unbalanced")
        result.append(total)
    return np.array(result)


def check(filename, seed, count, cap):
    with np.load(filename, allow_pickle=False) as f:
        lookup = f["lookup"]
        values = f["values"]
    with tempfile.TemporaryDirectory() as scratch:
        mask = Path(scratch) / "mask"
        (lookup[..., 1] > 0).astype("uint8").tofile(mask)
        for swap in (0.25, 0.50):
            for gamma in (0, 0.125, 0.5):
                records = subprocess.check_output(
                    [
                        "./first_hit",
                        str(mask),
                        str(count),
                        str(seed),
                        str(swap),
                        str(gamma),
                        str(cap),
                    ],
                    text=True,
                )
                steps, rows = zip(*(r.split() for r in records.splitlines()))
                steps = np.array(steps, int)
                if len(steps) != count or (steps < 0).any():
                    raise ValueError("Censored test")
                x = np.array([list(r) for r in rows], int)
                if x.shape != (count, 102):
                    raise ValueError("Size")
                a = logabs(x, lookup, values)
                # Every bridge-only configuration has |amplitude| <= 2^-250.
                # Any proposed structural hit above that is accepted with certainty.
                if not a.min() > -250 * np.log(2):
                    raise ArithmeticError("Acceptance not guaranteed")
                print(
                    json.dumps(
                        dict(
                            **({"cap": cap} if cap else {}),
                            seed=seed,
                            count=count,
                            swap=swap,
                            gamma=gamma,
                            max_steps=int(steps.max()),
                            initial_hits=int(sum(steps == 0)),
                            mean_steps=steps.mean(),
                            median=np.median(steps),
                            p95=np.percentile(steps, 95),
                            min_logabs=a.min(),
                        ),
                        sort_keys=True,
                    ),
                    flush=True,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("params")
    p.add_argument("--seed", type=int, default=49317)
    p.add_argument("--count", type=int, default=1024)
    p.add_argument("--cap", type=int, default=0)
    a = p.parse_args()
    check(a.params, a.seed, a.count, a.cap)
