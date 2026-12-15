# SPDX-License-Identifier: Apache-2.0
"""Measure split-chain mixing, weight concentration and sign stability."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import rankdata
from scipy.special import ndtri
from fit_modes import digest, OUT


def rank_split(x):
    def score(a):
        z = ndtri((rankdata(a).reshape(a.shape)-.375)/(a.size+.25))
        w = z.var(1,ddof=1).mean()
        return float(np.sqrt(1-1/z.shape[1]+z.mean(1).var(ddof=1)/w)) if w>0 else None
    x = x.reshape(48,200)
    return [score(x),score(np.abs(x-np.median(x)))]


def ratio(e,log):
    w = np.exp(log-log.max())
    return (w*e).sum()/w.sum()


def analyze(p):
    cfg = json.loads((p/"fit.json").read_text())
    info = {"samples":{}}
    for b,seeds in cfg["test"].items():
        for s in seeds:
            src = OUT/f"samples_{s}.npz"
            dst = p/f"test_{s}.npz"
            with np.load(src) as r:
                assert int(r["base"])==int(b)
                x = r["positions"].reshape(24,400,26,2)
                z = np.exp(2j*np.pi*x)
                rho = z[:,:,:13].sum(2)-z[:,:,13:].sum(2)
                power = (np.abs(rho)**2).sum(-1)/26
                e = r["energy"]*1e6
                row = dict(base=int(b),sha256=digest(src),series_sha256=digest(dst),
                           rates=r["rates"].mean(0).tolist(),energy_rhat=rank_split(e),
                           spin_power_rhat=rank_split(power),arms={})
            with np.load(dst) as a:
                assert str(a["sha256"])==row["sha256"]
                np.testing.assert_array_equal(a["base"]*1e6,e)
                prev = a["previous"]
                e0 = e+1e6*prev[:,:,1]
                for name in ("simple","joint"):
                    l = a[name][:,:,0]
                    y = e+1e6*a[name][:,:,1]
                    w = np.exp(l-l.max())
                    order = np.argsort(l.ravel())[::-1]
                    frac = w.ravel()[order[:10]].sum()/w.sum()
                    halves = []
                    for sl in (np.s_[:,:200],np.s_[:,200:]):
                        halves.append(ratio(y[sl],l[sl])-ratio(e0[sl],prev[:,:,0][sl]))
                    keep = order[10:]
                    trimmed = ratio(y.ravel()[keep],l.ravel()[keep])-ratio(e0.ravel()[keep],prev[:,:,0].ravel()[keep])
                    row["arms"][name] = dict(logw_rhat=rank_split(l),top10_fraction=frac,
                                            drop_top10_vs_previous=trimmed,halves_vs_previous=halves)
            if (p/f"box_{s}.npz").is_file():
                row["box_sha256"] = digest(p/f"box_{s}.npz")
            info["samples"][s] = row
    (p/"provenance.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    analyze(Path("response-results"))
