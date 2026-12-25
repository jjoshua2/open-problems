"""Stochastic reconfiguration for propagator-backflow states (few, symmetry-tied parameters). Resumable."""
import argparse, os, time, json, numpy as np, scipy.linalg as sl, hubbf as H, pbf, start
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--init", default="start"); A("--lx", type=int, default=6); A("--ly", type=int, default=16); A("--nup", type=int, default=42); A("--lam", type=int, default=8); A("--ref", type=int, default=126); A("--mf")
A("--tau", type=float, default=0.4); A("--u", type=float, default=1.3); A("--g", type=float, default=0.3); A("--rh", type=int, default=2); A("--rb", type=int, default=3); A("--freeze", default=""); A("--tieB", default="uniform"); A("--gate", type=int, default=0); A("--mix", type=int, default=0); A("--tieH", default="uniform"); A("--tieT", default="uniform"); A("--tieJ", default="uniform"); A("--orbr", type=int, default=6)
A("--chains", type=int, default=128); A("--per", type=int, default=8); A("--thin", type=int, default=2); A("--burn", type=int, default=100); A("--steps", type=int, default=50); A("--lr", type=float, default=0.05); A("--shift", type=float, default=1e-2); A("--eps", type=float, default=1e-3); A("--mu", type=float, default=0.0); A("--maxd", type=float, default=0.3)
A("--seed", type=int, default=1); A("--save_min", type=float, default=5); A("--ema", type=float, default=0.9); A("--eval", type=int, default=0); a = ap.parse_args()
ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
d = {}; fresh = not os.path.exists(ck)
if not fresh: st, d = pbf.load(ck)
elif a.init != "start": st, d = pbf.load(a.init)
else:
    lat = H.Lattice(a.lx, a.ly); old, Z0, c0, w0, u0 = start.published(a.ref); ww = start.pair_by_distance(lat, w0, old); np.fill_diagonal(ww, -a.g); st, gap = pbf.start(a.lx, a.ly, a.nup, a.lam, eval(a.mf) if a.mf else start.FIT[a.ref], a.tau, a.u, ww, start.pair_by_distance(lat, u0, old), a.rh, a.rb, mix=a.mix); say("gaps", gap)
geo = st.geo; L = geo.L; nc = a.chains; cls, sc = pbf.tie(geo, freeze=tuple(filter(None, a.freeze.split(","))), gate=bool(a.gate), tieB=a.tieB, tieH=a.tieH, tieT=a.tieT, tieJ=a.tieJ, orbr=a.orbr); P = cls["n"]
if not fresh and "x" in d and len(d["x"]) == nc: x, rng, it = d["x"], d["rng"], int(d["it"])
else:
    it = 0; rng = H.seeds(nc, a.seed); x = d["x"][np.arange(nc) % len(d["x"])].copy() if "x" in d else H.random_conf(geo.lat, nc, *st.N, a.seed); t = time.time(); _, _, _, info = st.run(x, rng, seeded=False, burn=a.burn, single=True, eloc=False); say("warm-up", a.burn, "sweeps", round(time.time() - t, 1), "s", info)
if a.eval:
    t = time.time(); oc, oe, ol, info = st.run(x, rng, ns=a.eval, thin=a.thin, single=True); m, s1, s2 = H.blockerr(oe / L); say(f"eval E/site {m:.5f} +- {s1:.5f} ({s2:.5f}) var {oe.var() / L:.4f} acc {info[0]:.3f} drift {info[1]:.0e} {oe.size / (time.time() - t):.0f}/s"); raise SystemExit
say(json.dumps(vars(a)), "params", {q: v[1] - v[0] for q, v in cls["ranges"].items()}); end = it + a.steps; last = time.time(); mom = d["mom"] if not fresh and "mom" in d and len(d["mom"]) == P else np.zeros(P)
def align(p, ref): u, _, v = np.linalg.svd(p.T @ ref); return p @ (u @ v)
avg = None; ak = a.out + "_avg.npz"
if not fresh and os.path.exists(ak): sa, da = pbf.load(ak); avg = (sa, float(da["mass"]))
while it < end:
    T0 = time.time(); oc, oe, ol, info = st.run(x, rng, ns=a.per, thin=a.thin, single=True); T1 = time.time(); conf = oc.reshape(-1, L); e = oe.reshape(-1); n = len(e); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); ec = np.clip(e, med - 6 * s, med + 6 * s)
    _, _, _, O, bad = st.evaluate(conf, cls, sc, eloc=False); T2 = time.time(); pbf.lib.pthreads(4); O -= O.mean(0); O /= np.sqrt(n); ee = (ec - ec.mean()) / np.sqrt(n); f = O.T @ ee.astype(np.float32); dg = (O ** 2).sum(0).astype(float)
    # (S + shift diag S + eps) d = f - mu S mom  + ..., SPRING form
    r = ee - a.mu * (O @ mom.astype(np.float32)); M = 1 / (a.shift * dg + a.eps * dg.mean())
    if P > n: K = (O * M.astype(np.float32)) @ O.T; y = sl.solve(K.astype(float) + np.eye(n), r, assume_a="pos"); dx = M * (O.T @ y.astype(np.float32))
    else: S = (O.T @ O).astype(float); S[np.diag_indices(P)] += 1 / M; dx = sl.solve(S, (O.T @ r.astype(np.float32)).astype(float), assume_a="pos")
    mom = dx + a.mu * mom; step = a.lr * mom; q = np.linalg.norm(O @ step.astype(np.float32)); q0 = q
    if q > a.maxd: step *= a.maxd / q; q = a.maxd
    st = st.updated(cls, -step * sc); it += 1
    if avg is None: avg = (st, 1.0)
    else: sa, ms = avg; ms = min(ms + 1, 1 / (1 - a.ema)); q_ = 1 / ms; avg = (pbf.PState(geo, *st.N, [np.linalg.qr((1 - q_) * p + q_ * align(z, p))[0] for p, z in zip(sa.Phi, st.Phi)], st.U, **{k: (1 - q_) * getattr(sa, k) + q_ * getattr(st, k) for k in st.KEYS}), ms)
    err = oe.mean(0).std(ddof=1) / np.sqrt(nc)
    say(f"{it} E {e.mean() / L:.5f} +- {err / L:.5f} var {e.var() / L:.4f} |d| {q0:.3g} acc {info[0]:.3f} drift {info[1]:.0e} bad {int(info[2] + bad)} t {T1 - T0:.1f}+{T2 - T1:.1f}+{time.time() - T2:.1f}")
    if not np.isfinite(e.mean()): say("not finite, stop"); break
    if time.time() - last > 60 * a.save_min or it == end: st.save(ck, x=x, rng=rng, it=it, mom=mom); avg[0].save(ak, x=x, mass=avg[1]); last = time.time()
