"""minSR with SPRING momentum for the tensor-backflow state. Resumable: checkpoint (parameters, momentum, chains, random state) every few minutes.
Parameters: Z (2L x N orbitals), c (backflow coefficients), dW (free tensors, W = c * Z[site] + dW), pair factors tied over translations along x and the stripe period along y."""
import argparse, ctypes, os, time, json, numpy as np, scipy.linalg as sl, hubbf as H, start
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--init", default="start"); A("--lx", type=int, default=8); A("--ly", type=int, default=48); A("--nup", type=int, default=176); A("--lam", type=int, default=8); A("--ref", type=int, default=132)
A("--mf"); A("--chains", type=int, default=128); A("--per", type=int, default=16); A("--thin", type=int, default=1); A("--burn", type=int, default=100); A("--steps", type=int, default=100)
A("--lr", type=float, default=0.02); A("--shift", type=float, default=1e-2); A("--mu", type=float, default=0.9); A("--aW", type=float, default=1.0); A("--aZ", type=float, default=1.0); A("--aJ", type=float, default=0.1); A("--aC", type=float, default=0.1)
A("--period", type=int, default=0); A("--seed", type=int, default=1); A("--save_min", type=float, default=6); A("--maxnorm", type=float, default=0); A("--decay", type=float, default=0.0)
a = ap.parse_args(); N = None
ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()

if os.path.exists(ck): d = dict(np.load(ck)); fresh = False
elif a.init != "start": d = dict(np.load(a.init)); fresh = True
else:
    lat, Z, c, w, u, gap = start.start(a.lx, a.ly, a.lam, eval(a.mf) if a.mf else None, a.ref); d = dict(lx=a.lx, ly=a.ly, nup=a.nup, Z=Z / np.sqrt((Z ** 2).sum(1).mean()), c=c, w=w, u=u, v=np.zeros_like(w)); fresh = True
lat = H.Lattice(int(d["lx"]), int(d["ly"])); L = lat.L; Z, c = d["Z"], d["c"]; N = Z.shape[1]; nup = int(d["nup"]); w, u, v = d["w"], d["u"], d["v"]
dW = d["dW"].astype(np.float64) if "dW" in d else np.zeros((2, L, lat.E, N))
per = a.period or a.lam; cell = lat.y % per; dis = ((lat.x[None] - lat.x[:, None]) % lat.lx) * lat.ly + (lat.y[None] - lat.y[:, None]) % lat.ly; cls = (cell[:, None] * L + dis); nJ = per * L; cnt = np.bincount(cls.ravel(), minlength=nJ)
cT = cls.ravel(); order = np.argsort(cT, kind="stable"); used = nJ
def jfeat(conf):                       # d/d(tied w, u, v): sum over pairs of a class of q_i q_j / 2 (normalised by sqrt(class size))
    n = len(conf); up, dn = conf & 1, conf >> 1; q = np.stack([up + dn - 1, up - dn, ((up + dn) != 1) * 1], 1).astype(np.float32); g = np.empty((n, 3 * nJ), np.float32)
    H.lib.paircorr(H.C(L), H.C(per), H.P(cell32), H.P(SH32), H.C(n), H.C(3), H.P(q), ctypes.c_float(0.5 / np.sqrt(cnt[0])), H.P(g)); return g
SH = np.empty((L, L), int); i_ = np.arange(L)
for r in range(L): SH[:, r] = ((lat.x + r // lat.ly) % lat.lx) * lat.ly + (lat.y + r % lat.ly) % lat.ly
SH32, cell32 = SH.astype(np.int32), cell.astype(np.int32)
def jupd(m, x): t = x[cT].reshape(L, L) / np.sqrt(cnt[0]); return m + 0.5 * (t + t.T)
B = lambda conf, G: (H.C(L), H.C(N), H.C(lat.K), H.P(lat.nn), H.P(lat.nb), H.C(len(conf)), H.P(conf), H.P(G))
nc = a.chains; ns = nc * a.per
if "x" in d and len(d["x"]) == nc and not fresh: x, rng, seeded, it = d["x"].copy(), d["rng"].copy(), True, int(d["it"])
else:
    rng = H.seeds(nc, a.seed); seeded = False; it = 0; st = H.State(lat, H.tensor(lat, Z, c) + dW, w, u, v); x = d["x"][np.arange(nc) % len(d["x"])].copy() if "x" in d else H.random_conf(lat, nc, nup, nup, a.seed)
    t = time.time(); _, _, _, info = st.run(x, rng, seeded=False, burn=a.burn, single=True, eloc=False); seeded = True; say("warm-up", a.burn, "sweeps", round(time.time() - t), "s", info)
mom = None
if a.mu > 0 and not fresh and "mW" in d: mom = [d[k].astype(np.float64) for k in ("mW", "mZ", "mC", "mJ")]
def save():
    t = dict(lx=lat.lx, ly=lat.ly, nup=nup, Z=Z, c=c, w=w, u=u, v=v, dW=dW.astype(np.float32), x=x, rng=rng, it=it, U=8.0)
    if mom is not None: t.update(mW=mom[0].astype(np.float32), mZ=mom[1], mC=mom[2], mJ=mom[3])
    np.savez(a.out + ".tmp.npz", **t); os.replace(a.out + ".tmp.npz", ck)
say(json.dumps(vars(a))); last = time.time(); end = it + a.steps
while it < end:
    T0 = time.time(); st = H.State(lat, H.tensor(lat, Z, c) + dW, w, u, v); oc, oe, ol, info = st.run(x, rng, ns=a.per, thin=a.thin, single=True); T1 = time.time()
    conf = oc.reshape(ns, L); e = oe.reshape(ns); raw = e; med = np.median(e); s = np.median(np.abs(e - med)) * 1.4826; e = np.clip(e, med - 6 * s, med + 6 * s)
    _, _, _, G, bad = st.evaluate(conf, eloc=False, G=True); T2 = time.time(); H.lib.set_threads(4)
    F = []; 
    if a.aJ > 0: F.append(np.sqrt(a.aJ) * jfeat(conf))
    if a.aC > 0: g = np.zeros((ns, 2 * L, lat.E), np.float32); H.lib.coefgrad(*B(conf, G), H.P(Z), H.P(g)); g = g.reshape(ns, -1); F.append(np.sqrt(a.aC) * g)
    T = np.zeros((ns, ns)); H.lib.gram(*B(conf, G), H.P(c), H.D(a.aW), H.D(a.aZ), H.P(T)); H.lib.set_threads(4)
    for f in F: f -= f.mean(0); T += f @ f.T
    m = T.mean(0); T = (T - m[:, None] - m[None] + m.mean()) / ns; T3 = time.time()
    eps = (e - e.mean()) / np.sqrt(ns)
    if mom is not None:                # O . previous step (in the scaled metric the step is alpha * O^T y)
        o = np.zeros(ns); full = mom[0] + c[..., None] * mom[1].reshape(2, L, N)[:, lat.sitee] ; H.lib.jvp(*B(conf, G), H.P(np.ascontiguousarray(full)), H.P(o)); H.lib.set_threads(4)
        k = 0
        if a.aJ > 0: o += F[0] @ (mom[3].ravel() / np.sqrt(a.aJ)); k = 1
        if a.aC > 0: o += F[k] @ (mom[2].ravel() / np.sqrt(a.aC))
        eps = eps - a.mu * (o - o.mean()) / np.sqrt(ns)
    y = sl.solve(T + a.shift * np.eye(ns), eps, assume_a="pos", overwrite_a=True) / np.sqrt(ns); y -= y.mean()
    gW = np.zeros((2, L, lat.E, N)); H.lib.vjp(*B(conf, G), H.P(y), H.P(gW)); gZ = np.zeros((2, L, N))
    for k in range(lat.E): np.add.at(gZ, (slice(None), lat.sitee[:, k]), c[:, :, k, None] * gW[:, :, k])
    k = 0; sJ = np.zeros(3 * nJ); sC = np.zeros_like(c)
    if a.aJ > 0: sJ = np.sqrt(a.aJ) * (F[0].T @ y.astype(np.float32)).astype(float); k = 1
    if a.aC > 0: sC = np.sqrt(a.aC) * (F[k].T @ y.astype(np.float32)).astype(float).reshape(c.shape)
    step = [a.aW * gW, a.aZ * gZ.reshape(2 * L, N), sC, sJ]
    if mom is not None: step = [p + a.mu * q for p, q in zip(step, mom)]
    if a.mu > 0: mom = step
    lr = a.lr / (1 + a.decay * it); dn2 = np.sqrt(sum((q ** 2).sum() for q in step))
    if a.maxnorm and lr * dn2 > a.maxnorm: lr = a.maxnorm / dn2
    if a.aW > 0: dW = dW - lr * step[0]
    Zn = Z - lr * step[1]; c = c - lr * step[2]; Z = Zn; sJ = step[3].reshape(3, nJ); w, u, v = [np.ascontiguousarray(jupd(q, -lr * j)) for q, j in zip((w, u, v), sJ)]
    it += 1; cm = oe.mean(0); err = cm.std(ddof=1) / np.sqrt(nc); T4 = time.time()
    say(f"{it} E {raw.mean() / L:.5f} +- {err / L:.5f} var {np.var(raw) / L:.4f} |d| {lr * dn2:.3g} acc {info[0]:.3f} drift {info[1]:.0e} bad {int(info[2])} t {T1 - T0:.0f}+{T2 - T1:.0f}+{T3 - T2:.0f}+{T4 - T3:.0f}")
    if not np.isfinite(raw.mean()): say("not finite, stop"); break
    if time.time() - last > 60 * a.save_min or it == end: save(); last = time.time()
