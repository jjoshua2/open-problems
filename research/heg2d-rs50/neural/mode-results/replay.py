# SPDX-License-Identifier: Apache-2.0
"""Reconstruct all held-out estimates in microhartree per electron."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parent


def stats(x):
    def sem(v):
        return v.std(ddof=1)/np.sqrt(v.size)
    return max(sem(x.mean(1)), *(sem(x.reshape(-1, n).mean(1)) for n in (20, 50, 100, 200)))


def combine(rows):
    out = {}
    for key in rows[0]:
        v, s = np.array([r[key] for r in rows]).T
        out[key] = [v.mean(), max(np.linalg.norm(s)/len(s), v.std(ddof=1)/np.sqrt(len(v)))]
    return out


def estimates(z, arms=("power", "full")):
    e = z["base"]*1e6
    values = {"base": (e.mean(), e-e.mean())}
    diag = {}
    for name in arms:
        logw, delta, q = z[name].transpose(2, 0, 1)
        w = np.exp(logw-logw.max())
        w /= w.mean()
        diag[name] = dict(overlap=1/np.mean(w**2), max_weight=w.max())
        for suffix, corr in (("", delta), ("_ibp", q)):
            local = e+1e6*corr
            m = (w*local).mean()
            values[name+suffix] = (m, w*(local-m))
    def diff(a, b):
        ma, ia = values[a]
        mb, ib = values[b]
        return [ma-mb, stats(ia-ib)]
    out = {k: [m, stats(i)] for k, (m, i) in values.items()}
    for end in ("", "_ibp"):
        for name in arms:
            out[name+end+"-base"] = diff(name+end, "base")
        if "full" in arms:
            out["extra"+end] = diff("full"+end, "power"+end)
        else:
            for name in ("charge", "spin"):
                out["both"+end+"-"+name] = diff("both"+end, name+end)
    arm = arms[-1]
    out[arm+"_local_minus_ibp"] = diff(arm, arm+"_ibp")
    return out, diag


def main(low=False):
    prefix = 'low' if low else ''
    arms = ('q5', 'charge', 'spin', 'both') if low else ('power', 'full')
    report = dict(units="microhartree/electron", tests={}, by_base={})
    for base in (310052, 685120):
        fit = json.loads((ROOT/f"{prefix}fit_{base}.json").read_text())
        for name, model in fit["models"].items():
            assert hashlib.sha256((ROOT/f"{prefix+'_' if low else ''}{name}_{base}.npz").read_bytes()).hexdigest() == model["sha256"]
        rows = []
        for seed in fit["test"]:
            path = ROOT/f"{prefix}test_{seed}.npz"
            assert hashlib.sha256(path.read_bytes()).hexdigest() == fit["samples"][str(seed)]["test_sha256"]
            with np.load(path, allow_pickle=False) as z:
                row, diag = estimates(z, arms)
            rows.append(row)
            report["tests"][seed] = dict(stats=row, diagnostics=diag)
        report["by_base"][base] = combine(rows)
    report["mean"] = combine(list(report["by_base"].values()))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--low", action="store_true")
    main(parser.parse_args().low)
