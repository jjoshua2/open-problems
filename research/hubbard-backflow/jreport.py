"""jreport.py file.npz ... : per cell the reweighted energy of every fit minus the reference, then contrasts averaged over the cells, errors by jackknife over chains"""
import sys, numpy as np
def est(E, W, L, keep):            # energy per site of every state, reweighted from the reference
    e, w = E[:, keep], 2 * W[:, keep]; w = np.exp(w - w.max((1, 2), keepdims=True)); return (w * e).sum((1, 2)) / w.sum((1, 2)) / L
def jk(E, W, L, f): n = E.shape[1]; i = np.arange(n); v = np.array([f(est(E, W, L, np.delete(i, q))) for q in range(n)]); return f(est(E, W, L, i)), np.sqrt((n - 1) * v.var(0))
tot = {}
for p in sys.argv[1:]:
    d = np.load(p); E, W, c = d["E"], d["W"], d["cell"]; L = c[0] * c[1]; nm = [f.split("/")[-1][:-4] for f in d["files"]]; w = np.exp(2 * W - (2 * W).max((1, 2), keepdims=True)); sh = w.sum((1, 2)) ** 2 / (w ** 2).sum((1, 2)) / w[0].size
    a, s = jk(E, W, L, lambda v: v); b, t = jk(E, W, L, lambda v: v - v[0]); print("cell", c.tolist(), "samples", E[0].size, "reference", nm[0], f"{a[0]:.6f}+-{s[0]:.6f}"); [print(f"   {n}: {x:+.6f} +- {y:.6f}  share {z:.2f}") for n, x, y, z in list(zip(nm, b, t, sh))[1:]]
    arm = lambda v, k: np.mean([x for x, n in zip(v, nm) if n[0] == k])
    for k, g in {"B-A": ("B", "A"), "D-A": ("D", "A"), "C-A": ("C", "A"), "B-D": ("B", "D")}.items():
        if {n[0] for n in nm} >= set(g): v, t = jk(E, W, L, lambda v: arm(v, g[0]) - arm(v, g[1])); print(f"   arm {k}: {v:+.6f} +- {t:.6f}"); tot.setdefault(k, []).append((v, t))
for k, z in tot.items(): z = np.array(z); print(f"mean over {len(z)} cells, {k}: {z[:, 0].mean():+.6f} +- {np.sqrt((z[:, 1] ** 2).sum()) / len(z):.6f}")
