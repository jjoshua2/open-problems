# SPDX-License-Identifier: Apache-2.0
"""Reconstruct all paired contrasts from frozen series. Requires NumPy only."""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
NEW = {310052: (975401,975402), 685120: (975405,975406)}
COMPARISONS = ("spin-base","map-base","joint-base","joint-spin","joint-map")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sem(v):
    return v.std(ddof=1)/np.sqrt(v.size)


def combine(rows):
    out = {}
    for k in rows[0]:
        v,s = np.array([r[k] for r in rows]).T
        out[k] = [v.mean(),max(np.linalg.norm(s)/len(s),sem(v))]
    return out


def estimate(series):
    e = series["base"]*1e6
    assert e.shape == (24,400)
    stats,diag = {},{}
    for kind in ("base","spin","map","joint"):
        pair = np.zeros((*e.shape,2)) if kind=="base" else series[kind]
        logw = pair[:,:,0]
        y = e+pair[:,:,1]*1e6
        w = np.exp(logw-logw.max())
        w /= w.mean()
        m = (w*y).mean()
        loo = ((w*y).sum()-(w*y).sum(1))/(w.sum()-w.sum(1))
        stats[kind] = m,w*(y-m),loo
        diag[kind] = dict(overlap=1/np.mean(w*w),max_weight=w.max(),energy=m)
    out = {}
    for label in COMPARISONS+("interaction",):
        if label=="interaction":
            terms = dict(joint=1,map=-1,spin=-1,base=1)
        else:
            a,b = label.split("-")
            terms = {a:1,b:-1}
        m,z,loo = (sum(c*stats[n][i] for n,c in terms.items()) for i in range(3))
        err = max(sem(z.mean(1)),(len(loo)-1)*sem(loo),
                  *(sem(z.reshape(-1,n).mean(1)) for n in (20,50,100,200)))
        out[label] = [m,err]
        diag[label] = dict(leave_one_chain_range=[loo.min(),loo.max()])
    return out,diag


def run():
    info = {"unit":"microhartree/electron","seeds":{},"bases":{}}
    meta = json.loads((ROOT/"provenance.json").read_text())
    for b,seeds in NEW.items():
        rows = []
        for s in seeds:
            path = ROOT/f"test_{s}.npz"
            assert digest(path)==meta["samples"][str(s)]["series_sha256"]
            with np.load(path) as data:
                out,d = estimate(data)
            rows.append(out)
            info["seeds"][s] = dict(contrasts=out,diagnostics=d)
        info["bases"][b] = combine(rows)
    info["mean"] = combine(list(info["bases"].values()))
    print(json.dumps(info,indent=2,allow_nan=False))


if __name__ == "__main__":
    run()
