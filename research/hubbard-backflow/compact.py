"""Short formulas for the learned tables, and what they cost: compact.py state.npz chains samples thin burn seed [names]. Every fit is weighted by how often an environment occurs."""
import sys, numpy as np, cbf, hubbf as H
S5 = cbf.S5; own = S5[0]; CNT = np.array([(S5[1:] == k).sum(0) for k in range(4)]).astype(float); SW = np.array([0, 2, 1, 3])       # states seen by the electron: 0 hole, 1 same spin, 2 opposite spin, 3 both
def weights(st, x):
    g = st.geo; w = 0
    for s in (x.astype(int), SW[x.astype(int)]): w = w + np.bincount((s + sum(4 ** (d + 1) * s[:, g.nn[:, d]] for d in range(4))).ravel(), minlength=1024)
    return w / w.sum()
def fit(t, w, feats):
    """feats: {own state: list of columns}; returns the fitted table, coefficients and weighted R2 per own state"""
    o = t.copy(); c = {}
    for k, F in feats.items(): m = own == k; X = np.stack([np.ones(m.sum())] + [f[m] for f in F], 1); W = w[m] + 1e-9; q = np.linalg.solve(X.T @ (W[:, None] * X), X.T @ (W * t[m])); o[m] = X @ q; mu = (W * t[m]).sum() / W.sum(); c[k] = (q.round(4), round(1 - (W * (t[m] - o[m]) ** 2).sum() / (W * (t[m] - mu) ** 2).sum(), 3))
    return o, c
h, u, d, p = CNT; free = h + d; F3 = [h, d, p]
FORM = dict(counts={k: F3 for k in range(4)}, exits={0: [p], 1: [p], 2: [h, d, p], 3: [free]}, exit1={0: [p], 1: [], 2: [free], 3: [free]}, const={k: [] for k in range(4)}, fmc={0: F3, 1: F3, 2: F3, 3: F3}, none=None)
def variant(st, w, f0="keep", fm="keep", ja="keep", hop="keep", kap="keep", verbose=False):
    k = {q: getattr(st, q).copy() for q in cbf.KEYS}
    for q, z in (("f0", f0), ("fm", fm), ("ja", ja)):
        if z == "keep": continue
        if z == "none": k[q][:] = 0; continue
        k[q], c = fit(k[q], w, FORM[z]); verbose and print("  ", q, z, c)
    for q, z in (("hop", hop), ("kap", kap)):
        if z == "none": k[q][:] = 0
        elif z == "axis": s = {"hop": [2, 3, 0, 1], "kap": [0, 3, 4, 1, 2]}[q]; k[q] = (k[q] + k[q][s]) / 2
    return cbf.State(st.geo, st.N, k.pop("Phi"), k.pop("b"), U=st.U, **k)
RUNS = dict(full={}, f0_counts=dict(f0="counts"), f0_exits=dict(f0="exits"), f0_exit1=dict(f0="exit1"), f0_const=dict(f0="const"), fm_counts=dict(fm="counts"), fm_none=dict(fm="none"), ja_none=dict(ja="none"), all_counts=dict(f0="counts", fm="counts", ja="none"), short=dict(f0="exits", fm="counts", ja="none", hop="axis", kap="axis"))
if __name__ == "__main__":
    st, D = cbf.load(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); names = sys.argv[7:] or list(RUNS); w = weights(st, D["x"]); base = None
    for n in names:
        s = variant(st, w, **RUNS[n], verbose=True); x = D["x"][np.arange(nc) % len(D["x"])].copy(); r = H.seeds(nc, seed); s.run(x, r, burn=burn, eloc=False); oc, oe, _, info = s.run(x, r, ns=ns, thin=thin); m, e, _ = H.blockerr(oe / st.geo.L); base = base or m; print(f"{n:12s} E {m:.5f} +- {e:.5f}  change {1e3 * (m - base):+.2f} mE  var/L {oe.var() / st.geo.L:.4f}", flush=True)
