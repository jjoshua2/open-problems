"""Stochastic reconfiguration of the conditioned propagator state and its two-body response together (after jtrain.py of N-04). Resumable; keeps a running average in out_avg.npz.
rtrain.py out --init state.npz (with coef, c0, tau, diag)"""
import argparse, os, time, numpy as np, scipy.linalg as sl, cbf, rbf, tbf, hubbf as H
ap = argparse.ArgumentParser(); A = ap.add_argument; A("out"); A("--init"); A("--spec", default="dict(pos=True)"); A("--chains", type=int, default=256); A("--per", type=int, default=16); A("--thin", type=int, default=1); A("--burn", type=int, default=20); A("--steps", type=int, default=50); A("--upto", type=int, default=10 ** 9, help="stop at this step, counted from the start"); A("--minutes", type=float, default=1e9); A("--lr", type=float, default=.06); A("--shift", type=float, default=.03); A("--b1", type=float, default=0, help="part of the last step that is kept where the samples say little"); A("--eps", type=float, default=3e-3)
A("--maxd", type=float, default=.3); A("--seed", type=int, default=1); A("--soft", type=float, default=-1); A("--ema", type=float, default=.93); A("--freeze", default=""); A("--fix0", type=int, default=0, help="1: response only"); A("--save_min", type=float, default=3); a = ap.parse_args(); ck = a.out + ".npz"; log = open(a.out + ".log", "a"); T00 = time.time(); EK = ("b", "f0", "fm", "hop", "kap", "ja", "w", "u", "v")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
fresh = not os.path.exists(ck); st, R, c, c0, d = rbf.load(a.init if fresh else ck); tau, diag, soft = R.tau, bool(d["diag"]), R.q.soft
if fresh and a.soft >= 0: soft = a.soft; R = rbf.Resp(st, tau, diag, soft)
L = st.geo.L; nc = a.chains; cls = cbf.classes(st.geo, freeze=tuple(filter(None, a.freeze.split(",")))); PA = cls["n"]; sc = 1 / np.sqrt(cls["size"]); lab, K = R.labels(**eval(a.spec, vars(rbf)))
def store(path, st, c, c0, **k): st.save(path, coef=c, c0=c0, tau=tau, diag=diag, soft=soft, **k)
if fresh: it = 0; r = H.seeds(nc, a.seed); x = d["x"][np.arange(nc) % len(d["x"])].copy(); R.run(c, c0, x, r, burn=a.burn, ns=0, eloc=False); say(vars(a), "parameters", PA, K); avg = None
else:
    x, r, it = d["x"], d["rng"], int(d["it"]); sa, da = cbf.load(a.out + "_avg.npz"); avg = {k: np.array(getattr(sa, k)) for k in EK}; avg.update(P=sa.Phi @ sa.Phi.T, c=np.array(da["coef"]), c0=float(da["c0"]), m=float(da["mass"]))
def average():
    global avg; cur = {k: np.array(getattr(st, k)) for k in EK}; cur.update(P=st.Phi @ st.Phi.T, c=c.copy(), c0=c0, m=1.0)
    if avg is None: avg = cur; return
    m = min(avg["m"] + 1, 1 / (1 - a.ema)); avg = {k: avg[k] + (cur[k] - avg[k]) / m if k != "m" else m for k in cur}
def save(): _, v = np.linalg.eigh(avg["P"]); store(a.out + "_avg.npz", cbf.State(st.geo, st.N, v[:, -st.N:], U=st.U, t2=st.t2, prof=st.prof, **{k: avg[k] for k in EK}), avg["c"], avg["c0"], mass=avg["m"], x=x); store(ck, st, c, c0, x=x, rng=r, it=it, prev=prev)
prev = d["prev"].copy() if not fresh and "prev" in d and len(d["prev"]) == PA + K + 1 else np.zeros(PA + K + 1); end = min(a.upto, it + a.steps); last = time.time()
while it < end and time.time() - T00 < 60 * a.minutes:
    t0 = time.time(); oc, oe, ol, info = rbf.run32(R, c, c0, x, r, ns=a.per, thin=a.thin, chains32=False); t1 = time.time(); e = oe.ravel().copy(); n = len(e); q = oc.reshape(n, L); med = np.median(e); s = 1.4826 * np.median(abs(e - med))
    R_ = R; O, F, av, _, bad = rbf.grad(R, c, c0, q, cls, lab, K); t2 = time.time(); X = np.hstack([O * sc, F, av[:, None] / L]).astype(np.float64)
    ec = np.clip(e, med - 6 * s, med + 6 * s); m0 = np.median(X, 0); lim = np.maximum(6 * np.percentile(abs(X - m0), 99, axis=0), 12 * X.std(0)) + 1e-12; X = np.clip(X, m0 - lim, m0 + lim); X -= X.mean(0); sd = X.std(0); keep = sd > 1e-7; v = sd ** 2; vb = np.r_[np.full(PA, v[:PA].mean()), np.full(K, np.median(v[PA:PA + K])), v[-1]]
    if a.fix0: keep[:PA] = False
    sd[~keep] = 1; X /= sd; X[:, ~keep] = 0; tbf.lib.tthreads(4); S = X.T @ X / n; f = X.T @ (ec - ec.mean()) / n; lam = a.shift + a.eps * vb / np.maximum(v, 1e-14); S[np.diag_indices(len(S))] += lam; pv = prev * sd * keep; dx = sl.solve(S, f - a.b1 * lam * pv / a.lr, assume_a="pos"); nrm = np.sqrt(((X @ dx) ** 2).mean()); h = a.lr * min(1, a.maxd / (a.lr * nrm)); dx = -h * dx / sd * keep
    prev = dx.copy()
    if not np.isfinite(dx).all() or bad or info[2]: say("stopped: not finite or singular", info, bad); break
    dc = dx[PA:PA + K]; st = st.updated(cls, dx[:PA] * sc) if not a.fix0 else st; c = c + rbf.expand(dc, lab); c0 = c0 + dx[-1]; R = rbf.Resp(st, tau, diag, soft); it += 1; average(); m = oe.mean(0)
    say(f"{it} E {e.mean() / L:.5f} +- {m.std(ddof=1) / nc ** .5 / L:.5f} var/L {s * s / L:.4f}/{e.var() / L:.4f} |d| {nrm:.3f} max {abs(dx[:PA] * sc).max():.3f}/{abs(dc).max():.3f} acc {info[0]:.3f} drift {info[1]:.0e} far {R_.far[0]} ({R_.far[1]:.0e}) t {t1 - t0:.1f}+{t2 - t1:.1f}+{time.time() - t2:.1f}")
    if time.time() - last > 60 * a.save_min: save(); last = time.time()
if avg is not None: save()
