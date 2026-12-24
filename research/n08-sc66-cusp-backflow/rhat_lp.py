import numpy as np, glob, json
def rhat(c):
    n, m = c.shape; h = n // 2
    c = np.concatenate([c[:h], c[h:2*h]], 1); n = h
    W = c.var(0, ddof=1).mean(); B = n * c.mean(0).var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))
out = {}
for d in sorted(glob.glob("runs/rs*")):
    fs = sorted(glob.glob(d + "/block*.npz"))
    if len(fs) < 2: 
        out[d] = dict(blocks=len(fs)); continue
    lp = np.concatenate([np.load(f)["lp"] for f in fs])   # (sweeps, chains)
    acc = [float(np.load(f)["acc"]) for f in fs]
    half = len(lp) // 2
    out[d] = dict(blocks=len(fs), sweeps=len(lp), rhat_lp_all=rhat(lp), rhat_lp_second_half=rhat(lp[half:]), acc=float(np.mean(acc)),
                  lp_mean_first_quarter=float(lp[:len(lp)//4].mean()), lp_mean_last_quarter=float(lp[-len(lp)//4:].mean()))
print(json.dumps(out, indent=1))
json.dump(out, open("results_rhat_logpsi.json", "w"), indent=1)
