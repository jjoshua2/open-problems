"""Refit the response on chains of the full state itself, where nothing is singular: rlin.py state out chunks seed [samples per chain and chunk]. State needs coef, c0, tau, diag. Resumable.
Per sample, relative to psi: a = c0 + c.f, columns (1, f) / a and H (psi0, psi0 f) / psi, local energy e. rlin.fit solves the linear problem; same held-out test as rfit.py"""
import sys, os, time, numpy as np, cbf, rbf, rfit, hubbf as H
def sample(st, d, out, n, seed, per=4, thin=2, nc=128, burn=60, say=print):
    L = st.geo.L; R = rbf.Resp(st, float(d["tau"]), bool(d["diag"])); lab = np.arange(R.P, dtype=np.int32); c, c0 = d["coef"], float(d["c0"]); ck = out + "_chain.npz"; done = 0
    if os.path.exists(ck): z = np.load(ck); x, r, done = z["x"], z["rng"], int(z["done"])
    else: r = H.seeds(nc, seed); x = d["x"][np.arange(nc) % len(d["x"])].copy(); R.run(c, c0, x, r, burn=burn, ns=0, eloc=False)
    while done < n:
        t = time.time(); q = R.run(c, c0, x, r, ns=per, thin=thin, eloc=False)[0].reshape(-1, L); t1 = time.time(); f, h, e0, l, bad = R.feat(q, lab, R.P); a = c0 + f.astype(float) @ c; e = (c0 * e0 + h.astype(float) @ c) / a; f = np.c_[1 / a, f / a[:, None]].astype(np.float32); h = np.c_[e0 / a, h / a[:, None]].astype(np.float32)
        np.savez(f"{out}_{done}.tmp.npz", f=f, fh=h, e=e, x=q); os.replace(f"{out}_{done}.tmp.npz", f"{out}_{done}.npz"); done += 1; np.savez(ck, x=x, rng=r, done=done); say(done, round(t1 - t, 1), round(time.time() - t1, 1), round(e.mean() / L, 6), round(e.std() / L ** .5, 4), bad, flush=True)
def labels(R, spec): lab, n = R.labels(**spec); return np.r_[0, np.where(lab >= 0, lab + 1, -1)], n + 1
def fit(R, F, B, e, spec, reg, d):
    lab, n = labels(R, spec); mu, (c,) = rfit.solve(rfit.reduce(F, lab, n), rfit.reduce(B, lab, n), e, [reg]); s = 1 - mu @ c; v = rbf.expand(c, lab); return s * d["coef"] + v[1:], s * float(d["c0"]) + v[0]
if __name__ == "__main__":
    st, d = cbf.load(sys.argv[1]); sample(st, d, sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 4); F, B, e, ch = rfit.load(sys.argv[2]); L = st.geo.L; R = rbf.Resp(st, float(d["tau"]), bool(d["diag"])); print(f"n {len(e)} E {e.mean() / L:.5f} +- {np.array([e[ch == k].mean() for k in range(128)]).std(ddof=1) / 128 ** .5 / L:.5f} var/L {e.var() / L:.4f}"); regs = [.03, .1, .3, 1]
    for sp in rfit.SPECS:
        if not bool(d["diag"]) and "shells" not in sp: continue
        lab, n = labels(R, sp); E, s, w = rfit.cv(rfit.reduce(F, lab, n), rfit.reduce(B, lab, n), e, ch, regs); print(f"{str({k: (v if k != 'ch' else 'site ops') for k, v in sp.items()}):46s} K {n:4d} " + " ".join(f"{r}:{a / L * 1e5:+.0f}({b / L * 1e5:.0f},ess {x:.2f})" for r, a, b, x in zip(regs, E, s, w)), flush=True)
