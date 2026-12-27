"""Basic convergence, overlap and sensitivity checks. Never produces a qualifying scorecard."""
from pathlib import Path
import json, sys
import numpy as np
from qrec_verify import stats
import closure
import closure3

def check(seed):
    pr = seed//10000
    mod = closure if pr==39 else closure3
    n = 21 if pr==39 else 14
    spec = json.loads(Path("closure-frozen.json" if pr==39 else "closure3-frozen.json").read_text())
    z = np.load(f"{pr}/{seed}.npz")
    e,x,la = z["e"],z["x"].reshape(-1,42),z["logabs"]
    vals = []
    for i in range(0,len(x),256):
        u,du,_ = mod.tilt(x[i:i+256],spec)
        vals.append(np.stack([u,.5*(du*du).sum(1)],axis=1))
    u,cost = np.vstack(vals).T.reshape(2,*e.shape)
    w = np.exp(2*u)
    y = w*(e+cost)
    resid = (y-w*y.mean()/w.mean())/w.mean() - (e-e.mean())
    # Re-estimate after deleting one complete chain and on temporal halves.
    def change(ix):
        return float((y[ix].sum()/w[ix].sum()-e[ix].mean())*1e6/n)
    idx = np.arange(len(e))
    a = y.sum(1)
    b = w.sum(1)
    c = e.sum(1)
    loo = ((a.sum()-a)/(b.sum()-b) - (c.sum()-c)/(e.size-e.shape[1]))*1e6/n
    out = dict(seed=seed, acceptance=float(z["acc"]), burn=int(z["burn"]),
               change=change(slice(None)), leave_chain_out=[float(loo.min()),float(loo.max())],
               time_halves=[change((slice(None),h)) for h in np.array_split(np.arange(e.shape[1]),2)],
               chains=len(e),draws=e.shape[1])
    for name,j in [("energy",e), ("logabs",la), ("tilt",u), ("paired_influence",resid)]:
        out[name] = dict(**stats.rhat(j), **stats.ess(j))
    print(seed, {k:round(out[k]["rhat"],4) for k in ("energy","logabs","tilt","paired_influence")},
          out["time_halves"],out["leave_chain_out"],flush=True)
    Path(f"{seed}-quality.json").write_text(json.dumps(out,allow_nan=False,indent=2)+"\n")
for seed in sys.argv[1:]:
    check(int(seed))
