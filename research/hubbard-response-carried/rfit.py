"""Shared numbers of the propagator state and its two-body response trained together on one cell. rfit.py --out X --cell 6,16,44 --anchor G1.npz [--resp Y.npz] --steps N --per M
The anchor is any run of afit.py or rfit.py (its orbital steps are replayed on this cell); --resp takes the response from another run times one fitted factor, otherwise it is fitted from scratch."""
import argparse, os, time, json, numpy as np, scipy.linalg as sl, hubbf as H, pbf, cells as J, joint, resplib as Q
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--cell", required=True); A("--anchor"); A("--resp", default=""); A("--lam", type=int, default=8); A("--steps", type=int, default=60); A("--per", type=int, default=32); A("--chains", type=int, default=128); A("--thin", type=int, default=2); A("--chunks", type=int, default=16)
A("--lr", type=float, default=0.12); A("--lr1", type=float, default=0.03); A("--hold", type=float, default=0.5); A("--shift", type=float, default=0.05); A("--f32", action="store_true"); A("--eps", type=float, default=3e-3); A("--maxd", type=float, default=0.25); A("--seed", type=int, default=1); A("--save_min", type=float, default=4); a = ap.parse_args()
ck, log = a.out + ".npz", open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
ref = J.Ref(a.lam); c = J.Cell(ref, *map(int, a.cell.split(","))); L, nc, P = c.L, a.chains, ref.P; so = ref.sl("O")
def save():
    np.savez(ck + ".tmp.npz", th=th, hist=np.array(hist), ths=np.array(ths).reshape(-1, P), cs=np.array(cs), c0s=np.array(c0s), it=it, cpu=cpu, cells=a.cell, lam=a.lam, Phi0=Phi, x0=x, r0=r); os.replace(ck + ".tmp.npz", ck)
if os.path.exists(ck): d = np.load(ck); th, hist, ths, cs, c0s, it, cpu, Phi, x, r = d["th"], list(d["hist"]), list(d["ths"]), list(d["cs"]), list(d["c0s"]), int(d["it"]), float(d["cpu"]), d["Phi0"], d["x0"], d["r0"]
else:
    T = time.time(); say(json.dumps(vars(a)), "gap", round(c.gap, 3)); th, hist = J.tail(ref, a.anchor); Phi = c.Phi0
    for o in hist: Phi = c.rotate(Phi, o)
    st = c.state(th, Phi); F, Hh, e, x = Q.sample(st, a.chunks, a.seed + 50); co, c0 = Q.linear(F, Hh, e, L, coef=J.coefs(a.resp)[0] if a.resp else None, ncl=a.lam // 2, say=say); del F, Hh
    r = H.seeds(nc, a.seed); Q.Resp(st).run(co, c0, x, r, burn=20, eloc=False); it, ths, cs, c0s, cpu = 0, [], [co], [c0], time.time() - T; save()
lab, _ = Q.labels(a.lam // 2); u, lab2 = np.unique(lab, return_inverse=True); lab = lab2 - (u[0] < 0); K = lab.max() + 1; order = np.argsort(np.where(lab < 0, K, lab), kind="stable"); cnt = np.bincount(lab[lab >= 0]); stt = np.r_[0, np.cumsum(cnt)[:-1]]; tot = cnt.sum(); red = lambda F: np.add.reduceat(F[:, order[:tot]], stt, axis=1)
cn = np.ones(P); [np.add.at(cn, (ref.lab[q][ref.lab[q] >= 0] + ref.off[q]).ravel(), 1.0 / ref.g.L) for q in J.TAB + ("O",)]; sc = 1 / np.sqrt(cn); jj = ref.off["J"] + 2 * J.JX * J.JY; jn = J.JX * J.JY; last = time.time(); co, c0 = cs[-1], c0s[-1]
while it < a.steps:
    T0 = time.time(); st = c.state(th, Phi); R = Q.Resp(st); oc, oe, _, info = (Q.run32(R, co, c0, x, r, a.per, a.thin) if a.f32 else R.run(co, c0, x, r, ns=a.per, thin=a.thin)); T1 = time.time(); conf = oc.reshape(-1, L); e = oe.ravel(); n = len(e)
    O, F, av, _, bad = joint.grad(st, R, co, c0, conf, c.cls, (sc * c.w).copy()); nP = ((conf == 0) | (conf == 3)).sum(1).astype(np.float32); O[:, jj:jj + jn] -= nP[:, None] * (J.PBAR * c.nj * sc[jj:jj + jn]).astype(np.float32)
    Fr = red(F).astype(np.float64); ia = 1 / av; mu = (Fr * ia[:, None]).mean(0) / ia.mean(); X = np.hstack([O.astype(np.float64), (Fr - mu) * ia[:, None], ia[:, None]]); del O, F; T2 = time.time()
    med = np.median(e); s = 1.4826 * np.median(abs(e - med)); ec = np.clip(e, med - 6 * s, med + 6 * s); m0 = np.median(X, 0); lim = np.maximum(6 * np.percentile(abs(X - m0), 99, axis=0), 12 * X.std(0)) + 1e-12; X = np.clip(X, m0 - lim, m0 + lim); X -= X.mean(0); sd = X.std(0); keep = sd > 1e-7; v = sd ** 2; k_ = keep[:P]
    vb = np.r_[np.full(P, v[:P][k_].mean()), np.full(K, np.median(v[P:P + K])), v[-1]]; sd[~keep] = 1; X /= sd; X[:, ~keep] = 0; pbf.lib.pthreads(4); S = X.T @ X / n; f = X.T @ (ec - ec.mean()) / n; S[np.diag_indices(len(S))] += a.shift + a.eps * vb / np.maximum(v, 1e-14); dx = sl.solve(S, f, assume_a="pos"); q = np.sqrt(((X @ dx) ** 2).mean())
    w = it / a.steps; lr = a.lr if w < a.hold else a.lr1 + (a.lr - a.lr1) * .5 * (1 + np.cos(np.pi * (w - a.hold) / (1 - a.hold))); h = lr * min(1, a.maxd / (lr * q)); dx = -h * dx / sd * keep; step = dx[:P] * sc; o = step[so].copy(); th = th + step; th[so] = 0; Phi = c.rotate(Phi, o)
    dc = dx[P:P + K]; co = co + np.append(dc, 0)[lab] * (lab >= 0); c0 = c0 + dx[-1] - mu @ dc; z = 1 / np.median(np.abs(av)); co = co * z; c0 = c0 * z; hist.append(o); ths.append(th.copy()); cs.append(co); c0s.append(c0); it += 1; cpu += time.time() - T0
    say(f"{it} E {e.mean() / L:.5f} +- {oe.mean(0).std(ddof=1) / np.sqrt(nc) / L:.5f} var {s * s / L:.4f}/{e.var() / L:.4f} |d| {q * lr:.3f} lr {lr:.3f} acc {info[0]:.3f} drift {info[1]:.0e} bad {bad} t {T1 - T0:.1f}+{T2 - T1:.1f}+{time.time() - T2:.1f} cpu {cpu:.0f}")
    if not np.isfinite(e.mean()): say("stop: not finite"); raise SystemExit(1)
    if time.time() - last > 60 * a.save_min or it == a.steps: save(); last = time.time()
