# cross-start split R-hat of log|psi| and of the per-chain mean radius (start diagnostic).
import numpy as np, glob, json, sys
from common import N
def rhat(c):
    n, m = c.shape; h = n // 2
    c = np.concatenate([c[:h], c[h:2*h]], 1); n = h
    W = c.var(0, ddof=1).mean(); B = n * c.mean(0).var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))
def load(d, drop):
    fs = [f for f in sorted(glob.glob(d + "/block*.npz")) if int(f[-8:-4]) >= drop]
    lp = np.concatenate([np.load(f)["lp"] for f in fs])
    X = np.concatenate([np.load(f)["X"] for f in fs])  # (sweeps, chains, 198)
    return lp, X
out = {}
for rs in (1, 5):
  L = (N * 4 * np.pi / 3) ** (1 / 3) * rs
  for tag in ("base", "proj"):
    for drop in (0, 4, 8):
      try:
        lu, Xu = load(f"runs/rs{rs}_{tag}_uniform", drop); lc, Xc = load(f"runs/rs{rs}_{tag}_compressed", drop)
      except ValueError:
        continue
      n = min(len(lu), len(lc))
      both = np.concatenate([lu[-n:], lc[-n:]], 1)
      def rad(X):
          r = X.reshape(len(X), X.shape[1], N, 3)
          c = r.mean(2, keepdims=True)
          dd = r - c; dd -= L * np.round(dd / L)
          return np.sqrt((dd ** 2).sum(-1)).mean(-1)
      rb = np.concatenate([rad(Xu[-n:]), rad(Xc[-n:])], 1)
      out[f"rs{rs}_{tag}_drop{drop}"] = dict(sweeps_each=int(n), rhat_lp_cross=rhat(both), rhat_radius_cross=rhat(rb),
          lp_uniform=float(lu[-n:].mean()), lp_compressed=float(lc[-n:].mean()),
          rad_uniform=float(rad(Xu[-n:]).mean()), rad_compressed=float(rad(Xc[-n:]).mean()))
for k, v in out.items(): print(k, {a: round(b, 4) for a, b in v.items()})
json.dump(out, open("results_rhat_cross.json", "w"), indent=1)
