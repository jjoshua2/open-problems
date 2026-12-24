"""Stochastic reconfiguration of the conditioned propagator state and its two-body response together (after jtrain.py of N-04). Resumable; keeps a running average in out_avg.npz.
rtrain.py out --init state.npz (with coef, c0, tau, diag)"""
import argparse, os, time, numpy as np, scipy.linalg as sl, cbf, rbf, tbf, hubbf as H
ap = argparse.ArgumentParser(); A = ap.add_argument; A("out"); A("--init"); A("--spec", default="dict(pos=True)"); A("--chains", type=int, default=256); A("--per", type=int, default=16); A("--thin", type=int, default=1); A("--burn", type=int, default=20); A("--steps", type=int, default=50); A("--minutes", type=float, default=1e9); A("--lr", type=float, default=.06); A("--shift", type=float, default=.03); A("--eps", type=float, default=3e-3)
A("--maxd", type=float, default=.3); A("--seed", type=int, default=1); A("--ema", type=float, default=.93); A("--freeze", default=""); A("--fix0", type=int, default=0, help="1: response only"); A("--save_min", type=float, default=3); a = ap.parse_args(); ck = a.out + ".npz"; log = open(a.out + ".log", "a"); T00 = time.time(); EK = ("b", "f0", "fm", "hop", "kap", "ja", "w", "u", "v")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
fresh = not os.path.exists(ck); st, d = cbf.load(a.init if fresh else ck); c, c0, tau, diag = np.array(d["coef"]), float(d["c0"]), float(d["tau"]), bool(d["diag"]); L = st.geo.L; nc = a.chains; cls = cbf.classes(st.geo, freeze=tuple(filter(None, a.freeze.split(",")))); PA = cls["n"]; sc = 1 / np.sqrt(cls["size"]); R = rbf.Resp(st, tau, diag); lab, K = R.labels(**eval(a.spec, vars(rbf)))
def store(path, st, c, c0, **k): st.save(path, coef=c, c0=c0, tau=tau, diag=diag, **k)
if fresh: it = 0; r = H.seeds(nc, a.seed); x = d["x"][np.arange(nc) % len(d["x"])].copy(); R.run(c, c0, x, r, burn=a.burn, ns=0, eloc=False); say(vars(a), "parameters", PA, K); avg = None
else:
    x, r, it = d["x"], d["rng"], int(d["it"]); sa, da = cbf.load(a.out + "_avg.npz"); avg = {k: np.array(getattr(sa, k)) for k in EK}; avg.update(P=sa.Phi @ sa.Phi.T, c=np.array(da["coef"]), c0=float(da["c0"]), m=float(da["mass"]))
def average():
    global avg; cur = {k: np.array(getattr(st, k)) for k in EK}; cur.update(P=st.Phi @ st.Phi.T, c=c.copy(), c0=c0, m=1.0)
    if avg is None: avg = cur; return
    m = min(avg["m"] + 1, 1 / (1 - a.ema)); avg = {k: avg[k] + (cur[k] - avg[k]) / m if k != "m" else m for k in cur}
def save(): _, v = np.linalg.eigh(avg["P"]); store(a.out + "_avg.npz", cbf.State(st.geo, st.N, v[:, -st.N:], U=st.U, t2=st.t2, prof=st.prof, **{k: avg[k] for k in EK}), avg["c"], avg["c0"], mass=avg["m"], x=x); store(ck, st, c, c0, x=x, rng=r, it=it)
end = it + a.steps; last = time.time()
while it < end and time.time() - T00 < 60 * a.minutes:
    t0 = time.time(); oc, oe, ol, info = R.run(c, c0, x, r, ns=a.per, thin=a.thin, single=True); t1 = time.time(); e = oe.ravel().copy(); n = len(e); q = oc.reshape(n, L); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); far = np.flatnonzero(~(abs(e - med) < 5 * s))
    if len(far): e[far] = R.run(c, c0, q[far].copy(), H.seeds(len(far), 1), ns=1, thin=0)[1][0]           # double precision where it matters
    O, F, av, _, bad = rbf.grad(R, c, c0, q, cls, lab, K); t2 = time.time(); ia = 1 / av; mu = (F * ia[:, None]).mean(0) / ia.mean(); X = np.hstack([O * sc, (F - mu) * ia[:, None], ia[:, None]]).astype(np.float64)
    ec = np.clip(e, med - 6 * s, med + 6 * s); m0 = np.median(X, 0); lim = np.maximum(6 * np.percentile(abs(X - m0), 99, axis=0), 12 * X.std(0)) + 1e-12; X = np.clip(X, m0 - lim, m0 + lim); X -= X.mean(0); sd = X.std(0); keep = sd > 1e-7; v = sd ** 2; vb = np.r_[np.full(PA, v[:PA].mean()), np.full(K, np.median(v[PA:PA + K])), v[-1]]
    if a.fix0: keep[:PA] = False
    sd[~keep] = 1; X /= sd; X[:, ~keep] = 0; tbf.lib.tthreads(4); S = X.T @ X / n; f = X.T @ (ec - ec.mean()) / n; S[np.diag_indices(len(S))] += a.shift + a.eps * vb / np.maximum(v, 1e-14); dx = sl.solve(S, f, assume_a="pos"); nrm = np.sqrt(((X @ dx) ** 2).mean()); h = a.lr * min(1, a.maxd / (a.lr * nrm)); dx = -h * dx / sd * keep
    if not np.isfinite(dx).all() or bad or info[2]: say("stopped: not finite or singular", info, bad); break
    dc = dx[PA:PA + K]; st = st.updated(cls, dx[:PA] * sc) if not a.fix0 else st; c = c + rbf.expand(dc, lab); c0 = c0 + dx[-1] - mu @ dc; z = 1 / np.median(np.abs(av)); c = c * z; c0 *= z; R = rbf.Resp(st, tau, diag); it += 1; average(); m = oe.mean(0)
    say(f"{it} E {e.mean() / L:.5f} +- {m.std(ddof=1) / nc ** .5 / L:.5f} var/L {s * s / L:.4f}/{e.var() / L:.4f} |d| {nrm:.3f} max {abs(dx[:PA] * sc).max():.3f}/{abs(dc).max():.3f} acc {info[0]:.3f} drift {info[1]:.0e} far {len(far)} t {t1 - t0:.1f}+{t2 - t1:.1f}+{time.time() - t2:.1f}")
    if time.time() - last > 60 * a.save_min: save(); last = time.time()
if avg is not None: save()
