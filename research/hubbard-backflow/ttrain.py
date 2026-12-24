"""Stochastic reconfiguration with the MARCH update for tbf states (Liu and Zhang, Eq. S29). Resumable: parameters, chains, random state and moments."""
import argparse, json, os, pickle, time, numpy as np, scipy.linalg as sl, hubbf as H, tbf, cbf
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--init", default="start"); A("--lx", type=int, default=6); A("--ly", type=int, default=16); A("--nel", type=int, default=84); A("--lam", type=int, default=8)
A("--rh", type=int, default=0); A("--rb", type=int, default=4); A("--tau", type=float, default=0.4); A("--u", type=float, default=1.0)
A("--chains", type=int, default=256); A("--per", type=int, default=32); A("--thin", type=int, default=2); A("--burn", type=int, default=300); A("--steps", type=int, default=100); A("--minutes", type=float, default=9)
A("--lr", type=float, default=0.1); A("--lr_end", type=float, default=0, help="geometric decay to this rate over --steps"); A("--shift", type=float, default=1e-3); A("--b1", type=float, default=0.95); A("--b2", type=float, default=0.995); A("--maxnorm", type=float, default=0.3); A("--freeze", default=""); A("--seed", type=int, default=1); A("--kind", default="tbf"); A("--save_min", type=float, default=2); A("--every", type=int, default=10); A("--onebody", default="", help="pickled one-body parameters (meanfield.py): train them instead of a free rotation of the orbitals"); A("--counts", default="", help="electrons per momentum in the one-body filling: global fills by energy, for partly filled stripes"); A("--U", type=float); A("--t2", type=float)
a = ap.parse_args(); T00 = time.time(); mod = dict(tbf=tbf, cbf=cbf)[a.kind]; ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
if os.path.exists(ck): st, d = mod.load(ck)
elif a.init != "start":
    st, d = mod.load(a.init); d = {k: d[k] for k in ("x",) if k in d}
    if a.kind == "tbf" and a.rh > st.geo.rh: g = tbf.Geo(st.geo.lx, st.geo.ly, st.geo.lam, a.rh, st.geo.rb); st = tbf.State(g, st.N, st.Phi, st.U, B=st.B, h0=st.h0, w=st.w, u=st.u, v=st.v)
else: st, gap = tbf.start(a.lx, a.ly, a.nel, a.lam, a.tau, a.u, rh=a.rh, rb=a.rb); d = {}; say("gap", gap)
if a.U is not None: st.U = a.U                               # couplings of the Hamiltonian; the wave function does not change
if a.t2 is not None: st.t2 = a.t2
L = st.geo.L; cls = mod.classes(st.geo, freeze=tuple(filter(None, a.freeze.split(",")))); nP = cls["n"]; sc = (1 / np.sqrt(cls["size"])).astype(np.float32); ob = None; nc = a.chains; it = int(d.get("it", 0))
say(json.dumps(vars(a)), "parameters", {k[1:]: v[1] - v[0] for k, v in cls.items() if k[0] == "r"})
if a.onebody:                                                    # vector of parameters: every class except the rotations, then h
    import onebody
    ob = onebody.OneBody(pickle.load(open(a.onebody if not os.path.exists(a.out + ".h.pkl") else a.out + ".h.pkl", "rb")), st.geo, st.N, a.counts or None); st.Phi = np.ascontiguousarray(ob.occ); rO = np.arange(*cls["rO"]); rest = np.setdiff1d(np.arange(nP), rO); full = nP
    sh = np.sqrt((cls["size"][rO][:, None] * ob.jac() ** 2).sum(0)); sh = np.where(sh > 1e-6 * sh.max(), 1 / np.maximum(sh, 1e-300), 0.0)      # 0: no effect on the occupied space
    sc = np.concatenate([sc[rest], sh]).astype(np.float32); nP = len(sc); say("one-body parameters", len(ob.x), "all", nP)
x = d["x"][np.arange(nc) % len(d["x"])].copy() if "x" in d else H.random_conf(st.geo.lat, nc, a.nel // 2, a.nel // 2, a.seed)
if "rng" in d and len(d["rng"]) == nc: rng = d["rng"].copy()
else: rng = H.seeds(nc, a.seed + 1000 * it); _, _, _, info = st.run(x, rng, burn=a.burn, ns=1, eloc=False); say("warm-up", a.burn, "sweeps", info)
same = "v2" in d and len(d["v2"]) == nP; v2 = d["v2"].copy() if same else np.ones(nP); prev = d["prev"].copy() if same else np.zeros(nP)
def save():
    st.save(ck, x=x, rng=rng, it=it, v2=v2, prev=prev)
    if ob: pickle.dump(ob.par(), open(a.out + ".h.tmp", "wb")); os.replace(a.out + ".h.tmp", a.out + ".h.pkl")
end = it + a.steps; last = time.time(); hist = []; first = it; rate = lambda i: a.lr * (a.lr_end / a.lr) ** ((i - first) / max(a.steps - 1, 1)) if a.lr_end else a.lr
while it < end and time.time() - T00 < 60 * a.minutes:
    t0 = time.time(); oc, oe, ol, info = st.run(x, rng, ns=a.per, thin=a.thin); t1 = time.time(); raw = oe.ravel() / L; med = np.median(raw); s = 1.4826 * np.median(np.abs(raw - med)); e = np.clip(raw, med - 6 * s, med + 6 * s)
    _, _, _, O, bad = st.evaluate(oc.reshape(-1, L), cls, eloc=False); t2 = time.time(); tbf.lib.tthreads(4)
    if ob: O = np.concatenate([O[:, rest], O[:, rO] @ ob.jac().astype(np.float32)], 1)
    O *= sc; O -= O.mean(0); n = len(e); S = (O.T @ O).astype(np.float64) / n; f = O.T @ (e - e.mean()).astype(np.float32) / n
    lamv = a.shift * np.maximum(np.sqrt(v2), 1e-8); S[np.diag_indices(nP)] += lamv; step = sl.solve(S, -rate(it) * f + a.b1 * lamv * prev, assume_a="pos"); nrm = np.linalg.norm(step)
    if nrm > a.maxnorm: step *= a.maxnorm / nrm
    v2 = a.b2 * v2 + (step - prev) ** 2; prev = step; err = oe.mean(0).std(ddof=1) / L / np.sqrt(nc)
    if not np.isfinite(step).all() or info[2] or bad: say("stopped: not finite or singular", info, bad); break
    u = step * sc
    if ob: ob.x = ob.x + u[len(rest):]; v = np.zeros(full); v[rest] = u[:len(rest)]; st = st.updated(cls, v, ortho=False); st.Phi = np.ascontiguousarray(ob.solve())
    else: st = st.updated(cls, u)
    it += 1; hist.append(raw.mean())
    if it % a.every == 0 or it == end: say(f"{it} E {raw.mean():.5f} +- {err:.5f} last10 {np.mean(hist[-10:]):.5f} var/L {raw.var() * L:.4f} |d| {nrm:.3g} acc {info[0]:.3f} drift {info[1]:.0e} t {t1 - t0:.2f}+{t2 - t1:.2f}+{time.time() - t2:.2f}")
    if time.time() - last > 60 * a.save_min: save(); last = time.time()
save()
