# SPDX-License-Identifier: Apache-2.0
"""Check the largest change after deleting a whole chain, without modifying the estimates."""
import json
from pathlib import Path
import numpy as np
from replay import RUNS, ARMS, HERE, PAIRS


def diagnostics(seeds):
    results = {}
    for s in seeds:
        with np.load(HERE/f"measure_{s}.npz",allow_pickle=False) as data:
            v = data["values"]
        w = v[...,3:]
        num,den = (v[...,:3]*w).sum(1),w.sum(1)
        means = num.sum(0)/den.sum(0)
        deleted = (num.sum(0)-num)/(den.sum(0)-den)
        for i,j in PAIRS:
            key = ARMS[i]+"_minus_"+ARMS[j]
            delta = means[i]-means[j]
            loo = deleted[:,i]-deleted[:,j]
            results.setdefault(key,[]).append((delta,loo-delta))
    out = {}
    for k,v in results.items():
        value = np.mean([d for d,_ in v])
        shifts = np.concatenate([x for _,x in v])/len(v)
        # We retain equal seed weighting after omitting a chain in one run.
        out[k] = dict(full=value,min_omitting_one=value+shifts.min(),
                      max_omitting_one=value+shifts.max(),largest_shift=max(abs(shifts)))
    return out


if __name__=="__main__":
    print(json.dumps(diagnostics([s for row in RUNS.values() for s in row[:2]]),
                     indent=2,allow_nan=False))
