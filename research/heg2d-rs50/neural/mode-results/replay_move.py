# SPDX-License-Identifier: Apache-2.0
"""Paired change of variables estimator for the longitudinal coordinate trial."""
import json
import numpy as np
from replay import ROOT, stats, combine


def main():
    report = dict(units="microhartree/electron", step=.01, tests={}, by_base={})
    for base in (310052, 685120):
        fit = json.loads((ROOT/f"lowfit_{base}.json").read_text())
        rows = []
        for seed in fit["test"]:
            with np.load(ROOT/f"move_{seed}.npz") as z, np.load(ROOT/f"lowtest_{seed}.npz") as ref:
                np.testing.assert_array_equal(z["base"], ref["base"])
                e = 1e6*z["base"]
                logw, corr = z["change"].transpose(2, 0, 1)
            w = np.exp(logw-logw.max())
            w /= w.mean()
            v = e+1e6*corr
            m = np.mean(w*v)
            influence = w*(v-m)-(e-e.mean())
            row = {"change": [m-e.mean(), stats(influence)]}
            rows.append(row)
            report["tests"][seed] = dict(stats=row, overlap=1/np.mean(w*w), max_weight=w.max())
        report["by_base"][base] = combine(rows)
    report["mean"] = combine(list(report["by_base"].values()))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
