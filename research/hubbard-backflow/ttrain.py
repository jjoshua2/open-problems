"""Stochastic reconfiguration with the MARCH update for tbf states (Liu and Zhang, Eq. S29). Resumable: parameters, chains, random state and moments."""
import argparse, json, os, time, numpy as np, scipy.linalg as sl, hubbf as H, tbf, cbf
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--init", default="start"); A("--lx", type=int, default=6); A("--ly", type=int, default=16); A("--nel", type=int, default=84); A("--lam", type=int, default=8)
A("--rh", type=int, default=0); A("--rb", type=int, default=4); A("--tau", type=float, default=0.4); A("--u", type=float, default=1.0)
A("--chains", type=int, default=256); A("--per", type=int, default=32); A("--thin", type=int, default=2); A("--burn", type=int, default=300); A("--steps", type=int, default=100); A("--minutes", type=float, default=9)
A("--lr", type=float, default=0.1); A("--lr_end", type=float, default=0, help="geometric decay to this rate over --steps"); A("--shift", type=float, default=1e-3); A("--b1", type=float, default=0.95); A("--b2", type=float, default=0.995); A("--maxnorm", type=float, default=0.3); A("--freeze", default=""); A("--seed", type=int, default=1); A("--kind", default="tbf"); A("--save_min", type=float, default=2); A("--ema", type=float, default=0.95, help="cbf: also keep an average of the parameters, in out_avg.npz")
a = ap.parse_args(); T00 = time.time(); mod = dict(tbf=tbf, cbf=cbf)[a.kind]; ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
if os.path.exists(ck): st, d = mod.load(ck)
elif a.init != "start":
    st, d = mod.load(a.init); d = {k: d[k] for k in ("x",) if k in d}
    if a.kind == "tbf" and a.rh > st.geo.rh: g = tbf.Geo(st.geo.lx, st.geo.ly, st.geo.lam, a.rh, st.geo.rb); st = tbf.State(g, st.N, st.Phi, st.U, B=st.B, h0=st.h0, w=st.w, u=st.u, v=st.v)
else: st, gap = tbf.start(a.lx, a.ly, a.nel, a.lam, a.tau, a.u, rh=a.rh, rb=a.rb); d = {}; say("gap", gap)
L = st.geo.L; cls = mod.classes(st.geo, freeze=tuple(filter(None, a.freeze.split(",")))); nP = cls["n"]; sc = (1 / np.sqrt(cls["size"])).astype(np.float32); nc = a.chains; it = int(d.get("it", 0))
say(json.dumps(vars(a)), "parameters", {k[1:]: v[1] - v[0] for k, v in cls.items() if k[0] == "r"})
x = d["x"][np.arange(nc) % len(d["x"])].copy() if "x" in d else H.random_conf(st.geo.lat, nc, (st.N + 1) // 2, st.N // 2, a.seed)
if "rng" in d and len(d["rng"]) == nc: rng = d["rng"].copy()
else: rng = H.seeds(nc, a.seed + 1000 * it); _, _, _, info = st.run(x, rng, burn=a.burn, ns=1, eloc=False); say("warm-up", a.burn, "sweeps", info)
same = "v2" in d and len(d["v2"]) == nP; v2 = d["v2"].copy() if same else np.ones(nP); prev = d["prev"].copy() if same else np.zeros(nP)
EK = ("b", "f0", "fm", "hop", "kap", "ja", "w", "u", "v"); avg = None; cnt = 0
def average():                                             # tables and the occupied projector; its N leading states are the orbitals of the average
    global avg, cnt
    if a.kind != "cbf" or not a.ema: return
    cnt += 1; f = max(1 - a.ema, 1 / cnt); cur = {k: getattr(st, k) for k in EK}; cur["P"] = (st.Phi @ st.Phi.T).astype(np.float32); avg = {k: v.copy() for k, v in cur.items()} if avg is None else {k: avg[k] + f * (cur[k] - avg[k]) for k in cur}
def save():
    st.save(ck, x=x, rng=rng, it=it, v2=v2, prev=prev)
    if avg is not None: _, v = np.linalg.eigh(avg["P"].astype(float)); cbf.State(st.geo, st.N, v[:, -st.N:], U=st.U, t2=st.t2, prof=st.prof, **{k: avg[k] for k in EK}).save(a.out + "_avg.npz", x=x, it=it)
end = it + a.steps; last = time.time(); hist = []; first = it; rate = lambda i: a.lr * (a.lr_end / a.lr) ** ((i - first) / max(a.steps - 1, 1)) if a.lr_end else a.lr
while it < end and time.time() - T00 < 60 * a.minutes:
    t0 = time.time(); oc, oe, ol, info = st.run(x, rng, ns=a.per, thin=a.thin); t1 = time.time(); raw = oe.ravel() / L; med = np.median(raw); s = 1.4826 * np.median(np.abs(raw - med)); e = np.clip(raw, med - 6 * s, med + 6 * s)
    _, _, _, O, bad = st.evaluate(oc.reshape(-1, L), cls, eloc=False); t2 = time.time(); tbf.lib.tthreads(4)
    O *= sc; O -= O.mean(0); n = len(e); S = (O.T @ O).astype(np.float64) / n; f = O.T @ (e - e.mean()).astype(np.float32) / n
    lamv = a.shift * np.maximum(np.sqrt(v2), 1e-8); S[np.diag_indices(nP)] += lamv; step = sl.solve(S, -rate(it) * f + a.b1 * lamv * prev, assume_a="pos"); nrm = np.linalg.norm(step)
    if nrm > a.maxnorm: step *= a.maxnorm / nrm
    v2 = a.b2 * v2 + (step - prev) ** 2; prev = step; err = oe.mean(0).std(ddof=1) / L / np.sqrt(nc)
    if not np.isfinite(step).all() or info[2] or bad: say("stopped: not finite or singular", info, bad); break
    st = st.updated(cls, step * sc); average(); it += 1; hist.append(raw.mean())
    if it % 4 == 0 or it == end: say(f"{it} E {raw.mean():.5f} +- {err:.5f} last10 {np.mean(hist[-10:]):.5f} var/L {raw.var() * L:.4f} |d| {nrm:.3g} acc {info[0]:.3f} drift {info[1]:.0e} t {t1 - t0:.2f}+{t2 - t1:.2f}+{time.time() - t2:.2f}")
    if time.time() - last > 60 * a.save_min: save(); last = time.time()
save()
