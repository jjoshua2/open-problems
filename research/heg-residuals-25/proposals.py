"""Fit on the first seed. Test the frozen coefficients on separate ensembles."""
import json
import sys
from pathlib import Path
import numpy as np
from modes import fit, evaluate

# Selected on discovery only. Primary is the simple density-only change.
jobs = [(39,390251,390252,['c_16','c_18','c_20','c_25','c_26','c_29']),
        (51,510253,510254,['s_4'])]
def train():
    for pr,seed,test,primary in jobs:
        names, f, metric, grad, se, means = fit(pr, seed)
        ratios = np.abs(grad/se)
        specs = dict(primary=primary, extended=[s for s,r in zip(names,ratios) if r>=2.5])
        result = dict(pr=pr, discovery=seed, validation=test, candidates={})
        for key, cols in specs.items():
            ids = [names.index(n) for n in cols]
            H = metric[np.ix_(ids,ids)]
            # Shrink poorly measured and nearly collinear terms. Limit the log tilt.
            a = -np.linalg.solve(H+.25*np.diag(H.diagonal()),grad[ids])
            a *= min(1., .15/np.std(f[:,ids]@a))
            result["candidates"][key] = {c:float(t) for c,t in zip(cols,a)}
        result["discovery_gradients"] = {k: [float(g),float(s)] for k,g,s in zip(names,grad,se)}
        Path(f"{pr}-frozen.json").write_text(json.dumps(result,indent=2)+"\n")
        print(result['candidates'])

def validate(only=None, override=None):
    for pr,seed,test,primary in jobs:
        if only and only != pr:
            continue
        spec = json.loads(Path(f"{pr}-frozen.json").read_text())
        assert (seed,test) == (spec["discovery"], spec["validation"])
        if override:
            test = override
        assert test != seed
        res = {key:evaluate(pr, test, coefs) for key,coefs in spec["candidates"].items()}
        print(test,res)
        Path(f"{test}-validation.json").write_text(json.dumps(res,indent=2)+"\n")

if __name__ == "__main__":
    if sys.argv[1] == "train":
        train()
    elif sys.argv[1] == "validate":
        validate(*map(int,sys.argv[2:]))
    else:
        raise ValueError("use train or validate")
