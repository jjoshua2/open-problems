"""Fit the shared numbers of joint.py on one or several cells at once. jfit.py --out X --cells "6,16,42,2048;8,16,56,1024" --steps N   (lx, ly, n_up, samples a step)
Objective: the plain mean over the cells of the energy per site. Metric: the same mean of the per-site covariances. Resumable, saves every few minutes."""
import argparse, os, time, json, numpy as np, scipy.linalg as sl, hubbf as H, pbf, joint as J
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--out", required=True); A("--cells", required=True); A("--steps", type=int, default=200); A("--stop", type=int, default=10**9); A("--lr", type=float, default=0.15); A("--lr1", type=float, default=0.03); A("--hold", type=float, default=0.5)
A("--shift", type=float, default=0.05); A("--eps", type=float, default=1e-3); A("--maxd", type=float, default=0.3); A("--chains", type=int, default=128); A("--thin", type=int, default=2); A("--burn", type=int, default=100); A("--seed", type=int, default=1); A("--save_min", type=float, default=4); A("--init", default=""); a = ap.parse_args()
ck, log = a.out + ".npz", open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
spec = [tuple(map(int, c.split(","))) for c in a.cells.split(";")]; ref = J.Ref(); cells = [J.Cell(ref, *c[:3]) for c in spec]; per = [max(1, c[3] // a.chains) for c in spec]; nc = a.chains; P = ref.P; so = ref.sl("O")
if os.path.exists(ck):
    d = np.load(ck); th, hist, ths, it, cpu = d["th"], list(d["hist"]), list(d["ths"]), int(d["it"]), float(d["cpu"]); Phi = [d[f"Phi{q}"] for q in range(len(cells))]; X = [d[f"x{q}"] for q in range(len(cells))]; R = [d[f"r{q}"] for q in range(len(cells))]
else:
    th, hist, ths, it, cpu = ref.th0.copy(), [], [], 0, 0.0; Phi = [c.Phi0 for c in cells]
    if a.init: d = np.load(a.init); th = J.fill(d["th"], ref, [J.Cell(ref, *map(int, z.split(",")[:3])) for z in str(d["cells"]).split(";")]); hist = list(d["hist"]); Phi = [__import__("functools").reduce(c.rotate, hist, c.Phi0) for c in cells]
    X = [H.random_conf(c.g.lat, nc, c.nup, c.nup, a.seed + 10 * q) for q, c in enumerate(cells)]; R = [H.seeds(nc, a.seed + 10 * q) for q in range(len(cells))]; T = time.time()
    for q, c in enumerate(cells): c.state(th, Phi[q]).run(X[q], R[q], seeded=False, burn=a.burn, single=True, eloc=False)
    cpu += time.time() - T; say(json.dumps(vars(a)), "numbers", P, "gaps", [round(c.gap, 3) for c in cells])
# scale: one over the root of the class size per site, taken from the reference lattice, so that every cell uses the same units
cnt = np.ones(P); [np.add.at(cnt, (ref.lab[q][ref.lab[q] >= 0] + ref.off[q]).ravel(), 1.0 / ref.g.L) for q in J.TAB + ("O",)]; sc = 1 / np.sqrt(cnt)
def save():
    np.savez(ck + ".tmp.npz", th=th, hist=np.array(hist), ths=np.array(ths), it=it, cpu=cpu, cells=a.cells, **{f"Phi{q}": Phi[q] for q in range(len(cells))}, **{f"x{q}": X[q] for q in range(len(cells))}, **{f"r{q}": R[q] for q in range(len(cells))}); os.replace(ck + ".tmp.npz", ck)
last = time.time()
while it < min(a.steps, a.stop):
    T0 = time.time(); rows, rhs, es, vs, ts = [], [], [], [], []; W = 1.0 / len(cells); badt = 0
    for q, c in enumerate(cells):
        t = time.time(); st = c.state(th, Phi[q]); oc, oe, _, info = st.run(X[q], R[q], ns=per[q], thin=a.thin, single=True); conf = oc.reshape(-1, c.L); e = oe.reshape(-1); n = len(e); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); ec = np.clip(e, med - 6 * s, med + 6 * s)
        O, bad = c.deriv(st, conf, sc); f = np.sqrt(W / n / c.L); O -= O.mean(0); O *= f; rows.append(O); rhs.append(((ec - ec.mean()) * f).astype(np.float32)); es.append((e.mean() / c.L, oe.mean(0).std(ddof=1) / np.sqrt(nc) / c.L)); vs.append(e.var() / c.L); ts.append(time.time() - t); badt += int(info[2] + bad)
    pbf.lib.pthreads(4); O = np.concatenate(rows); r = np.concatenate(rhs); S = (O.T @ O).astype(float); dg = np.diag(S).copy(); live = dg > 1e-12 * dg.max(); S[np.diag_indices(P)] += a.shift * dg + a.eps * dg[live].mean(); S[~live] = 0; S[:, ~live] = 0; S[~live, ~live] = 1; g = (O.T @ r).astype(float); g[~live] = 0
    dx = sl.solve(S, g, assume_a="pos"); u = it / a.steps; lr = a.lr if u < a.hold else a.lr1 + (a.lr - a.lr1) * 0.5 * (1 + np.cos(np.pi * (u - a.hold) / (1 - a.hold))); step = lr * dx; q0 = np.linalg.norm(O @ step.astype(np.float32)) * np.sqrt(96)
    if q0 > a.maxd: step *= a.maxd / q0
    step = -step * sc; th = th + step; o = step[so]; th[so] = 0; Phi = [c.rotate(p, o) for c, p in zip(cells, Phi)]; hist.append(o); ths.append(th.copy()); it += 1; cpu += time.time() - T0
    say(f"{it} E " + " ".join(f"{m:.5f}+-{s:.5f}" for m, s in es) + " var " + " ".join(f"{v:.4f}" for v in vs) + f" |d| {q0:.3g} lr {lr:.3f} acc {info[0]:.3f} bad {badt} t " + "+".join(f"{t:.1f}" for t in ts) + f" cpu {cpu:.0f}")
    if not np.isfinite(sum(m for m, _ in es)) or badt > 50: say("stop: not finite or too many singular states"); raise SystemExit(1)
    if time.time() - last > 60 * a.save_min or it >= min(a.steps, a.stop): save(); last = time.time()
