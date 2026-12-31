"""Stochastic reconfiguration for the paired states: all tables of the cbf state, its orbitals, and every singlet pair shape of pairfit.shapes. Same update as ttrain.py.
Starts from a paired state, or from a cbf state with a weak pairing field, or resumes from --out. Without stripes a d-wave field vanishes for some occupied momenta (such as zero), whose pair amplitude would be infinite: give --reg, an on-site part."""
import argparse, json, os, time, numpy as np, scipy.linalg as sl, hubbf as H, tbf, cbf, ppf, pairscan, pairfit
ap = argparse.ArgumentParser(); A = ap.add_argument; A("--init"); A("--out", required=True); A("--channel", default="d"); A("--field", type=float, default=.03); A("--gap", type=float, default=.3); A("--reg", type=float, default=0); A("--chains", type=int, default=256); A("--per", type=int, default=16); A("--thin", type=int, default=1)
A("--burn", type=int, default=40); A("--steps", type=int, default=50); A("--lr", type=float, default=1.0); A("--shift", type=float, default=.01); A("--b1", type=float, default=.95); A("--b2", type=float, default=.995); A("--maxnorm", type=float, default=.3); A("--minutes", type=float, default=20); A("--nopair", action="store_true"); A("--U", type=float); A("--t2", type=float); A("--lr_end", type=float, default=0)
a = ap.parse_args(); T0 = time.time(); ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
if os.path.exists(ck): st, d = ppf.load(ck); dF = d["dF"]
else:
    b, d = cbf.load(a.init); F = d.get("F"); d = {"x": d["x"]}; Z = np.zeros((b.geo.L,) * 2)
    if F is None:
        h, lo, hi = pairscan.onebody(b); q = np.linalg.qr(b.Phi)[0]; Q = np.eye(len(h)) - q @ q.T; F, inf = ppf.pairfunction(h + a.gap * Q, a.field * (pairscan.channels(b.geo)[a.channel] + a.reg * np.eye(b.geo.L)), b.N); say("pair field", a.channel, a.field, inf)
    else: q = np.linalg.eigh(F @ F.T)[1][:, -b.N:]; Q = np.eye(len(F)) - q @ q.T      # a paired state, for example from pairmf.py
    dF = np.array([Q @ np.block([[Z, S], [-S, Z]]) @ Q for S in (ppf.signed(S, b.geo) for S in pairfit.shapes(b.geo)[0])]); dF = (dF - dF.transpose(0, 2, 1)) / 2; st = ppf.State(b, F); dF *= np.linalg.norm(Q @ F @ Q) / np.linalg.norm(dF, axis=(1, 2))[:, None, None]
if a.U is not None: st.b.U = a.U
if a.t2 is not None: st.b.t2 = a.t2
if a.nopair: dF = dF[:0]
g = st.geo; L = g.L; cls = cbf.classes(g); nT = cls["n"]; nP = nT + len(dF); sc = np.append(1 / np.sqrt(cls["size"]), np.ones(len(dF))).astype(np.float32); nc = a.chains; x = d["x"][np.arange(nc) % len(d["x"])].astype(np.int8).copy(); it = int(d.get("it", 0))
rng = d["rng"].copy() if "rng" in d and len(d["rng"]) == nc else H.seeds(nc, 5 + it); same = "v2" in d and len(d["v2"]) == nP; v2 = d["v2"].copy() if same else np.ones(nP); prev = d["prev"].copy() if same else np.zeros(nP); say(json.dumps(vars(a)), "tables", nT, "pair shapes", len(dF)); st.run(x, rng, burn=a.burn, ns=0, eloc=False)
def save(): st.save(ck, x=x, rng=rng, it=it, v2=v2, prev=prev, dF=dF)
end = it + a.steps; hist = []; first = it; rate = lambda i: a.lr * (a.lr_end / a.lr) ** ((i - first) / max(a.steps - 1, 1)) if a.lr_end else a.lr; cbf.lib.cthreads(4)
while it < end and time.time() - T0 < 60 * a.minutes:
    t0 = time.time(); oc, oe, ol, info = st.run(x, rng, ns=a.per, thin=a.thin, every=8); t1 = time.time(); raw = oe.ravel() / L; med = np.median(raw); s = 1.4826 * np.median(np.abs(raw - med)); e = np.clip(raw, med - 6 * s, med + 6 * s); _, O, bad = st.derivatives(oc.reshape(-1, L), cls, dF); t2 = time.time(); cbf.lib.cthreads(4)
    O *= sc; O -= O.mean(0); n = len(e); S = (O.T @ O).astype(np.float64) / n; f = O.T @ (e - e.mean()).astype(np.float32) / n; lam = a.shift * np.maximum(np.sqrt(v2), 1e-8); S[np.diag_indices(nP)] += lam; step = sl.solve(S, -rate(it) * f + a.b1 * lam * prev, assume_a="pos"); nrm = np.linalg.norm(step)
    if nrm > a.maxnorm: step *= a.maxnorm / nrm
    if not np.isfinite(step).all() or info[2] or bad: say("stopped: not finite or singular", info, bad); break
    v2 = a.b2 * v2 + (step - prev) ** 2; prev = step; st = st.updated(cls, step * sc, dF); k = np.abs(st.F).max(); st.F /= k; dF = dF / k; it += 1; hist.append(raw.mean())
    if it % 10 == 0: save()
    if it % 5 == 0 or it == end: say(f"{it} E {raw.mean():.5f} +- {oe.mean(0).std(ddof=1) / L / nc ** .5:.5f} last10 {np.mean(hist[-10:]):.5f} var/L {raw.var() * L:.4f} |d| {nrm:.3g} pair part {np.linalg.norm(step[nT:]):.3g} acc {info[0]:.3f} drift {info[1]:.0e} t {t1 - t0:.1f}+{t2 - t1:.1f}+{time.time() - t2:.1f}")
save()
