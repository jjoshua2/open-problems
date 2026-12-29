"""Fit t, m, q of the first-order factor by reweighting a separate pilot sample (seed 201)."""
import os, sys, json, ctypes, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair, cells
from scipy.optimize import minimize
here = os.path.dirname(os.path.abspath(__file__))
z = np.load(os.path.join(here, "..", "host.npz"))
L, M, b, J = cells.cell(str(z["name"])); N = L * M
c = pair.Cell(N, b, J, z["f"])
I, ip, dp = pair.I, pair.ip, pair.dp
pair._l.table1.argtypes = [I, I, ip, ip, dp, dp, I, ip, dp, dp]
m0, q0 = -54.85266736029199, 37.215403809691246
t0 = 0.25
C, K = 64, 40
x = np.concatenate([z["x"]] * 4).astype(np.int32)
x, o, a, xs = c.run(x, pair.factor(t0, m0, q0), 201, 200, K, 4, 0)
X = np.ascontiguousarray(xs.reshape(-1, N), np.int32)
O = np.empty((len(X), 2)); RB = np.empty((len(X), len(b), 3))
pair._l.table1(N, len(b), c.bi, c.bj, c.J, c.f, len(X), X, O, RB)
np.savez(os.path.join(here, "..", "runs", "pilot.npz"), X=X, O=O, RB=RB)
r, Eb, Rb = RB[..., 0], RB[..., 1], RB[..., 2]
act = r != 0
diag = np.where(act, -c.J / 4, c.J / 4).sum(1)
def F(E, R, t, m, q):
    u = E - m; a = 1 / (1 + (R / q) ** 2); return np.exp(-t * a * u) * (1 - t * (1 - a) * u)
F0 = F(O[:, 0], O[:, 1], t0, m0, q0)
def est(p, sel=slice(None)):
    t, dm, lq = p; m = m0 + dm; q = q0 * np.exp(lq)
    f = F(O[sel, 0], O[sel, 1], t, m, q)
    fb = F(Eb[sel], Rb[sel], t, m, q)
    e = diag[sel] + np.where(act[sel], .5 * c.J * r[sel] * fb, 0).sum(1) / f
    w = (f / F0[sel]) ** 2
    return (w * e).sum() / w.sum() / N, w.sum() ** 2 / (w * w).sum() / len(w)
tr = np.arange(len(X)) < len(X) // 2
def obj(p):
    if p[0] <= 0 or p[0] > 1.5 or abs(p[2]) > 3: return 1.
    e, eff = est(p, tr); return e if eff > 0.5 else 1.
best = minimize(obj, [0.29, 0., 0.], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-6, maxiter=300))
print("fit", best.x, "train", est(best.x, tr), "held", est(best.x, ~tr))
print("start t=0.288 held", est([0.2882, 0, 0], ~tr))
t, dm, lq = best.x
json.dump(dict(t=float(t), m=float(m0 + dm), q=float(q0 * np.exp(lq)), train=est(best.x, tr), held=est(best.x, ~tr)), open(os.path.join(here, "..", "runs", "fit.json"), "w"), indent=1)
