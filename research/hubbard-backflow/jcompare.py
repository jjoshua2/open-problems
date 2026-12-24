"""Energy difference of two fits carried to the same cell, on common samples drawn from the first and then from the second:
jcompare.py a.npz b.npz lx,ly,nup out.npz seed chains per [burn]    resumable; per sample the energies of both states and log|psi_b / psi_a| are kept"""
import sys, os, time, numpy as np, hubbf as H, pbf, joint as J
fa, fb, cell, out, seed, nc, per = sys.argv[1], sys.argv[2], tuple(map(int, sys.argv[3].split(","))), sys.argv[4], *map(int, sys.argv[5:8]); burn = int(sys.argv[8]) if len(sys.argv) > 8 else 150
ref = J.Ref(); c = J.Cell(ref, *cell); S = [J.build(c, f) for f in (fa, fb)]; L = c.L
def side(D, k):                    # E_b - E_a and E_a, E_b from samples of state k; reweighting the other one, jackknife over chains
    ea, eb, lw = D; w = 2 * (lw if k == 0 else -lw); w = np.exp(w - w.max()); own, oth = (ea, eb) if k == 0 else (eb, ea); n = len(w); al = (w * oth).sum(1), w.sum(1), own.sum(1)
    f = lambda i: ((al[0][i].sum() / al[1][i].sum() - al[2][i].sum() / own[i].size) / L) * (1 if k == 0 else -1); jk = np.array([f(np.delete(np.arange(n), q)) for q in range(n)]); return f(np.arange(n)), np.sqrt((n - 1) * jk.var()), w.sum() ** 2 / (w ** 2).sum() / w.size
if os.path.exists(out): d = np.load(out); x, r, D = [d["x0"], d["x1"]], [d["r0"], d["r1"]], [d["D0"], d["D1"]]
else:
    x, r, D = [], [], [np.empty((3, nc, 0))] * 2
    for k in range(2): x.append(H.random_conf(c.g.lat, nc, c.nup, c.nup, seed + k)); r.append(H.seeds(nc, seed + k)); S[k].run(x[k], r[k], seeded=False, burn=burn, single=True, eloc=False)
while D[1].shape[2] < per:
    t = time.time()
    for k in range(2):
        if D[k].shape[2] >= per: continue
        oc, oe, ol, _ = S[k].run(x[k], r[k], ns=4, thin=3, single=True); conf = oc.reshape(-1, L).copy(); e2, l2, *_ = S[1 - k].evaluate(conf); _, l1, *_ = S[k].evaluate(conf, eloc=False); e2, lw = e2.reshape(4, nc), (l2 - l1).reshape(4, nc); D[k] = np.concatenate([D[k], np.stack([oe, e2, lw] if k == 0 else [e2, oe, -lw]).transpose(0, 2, 1)], 2)
    np.savez(out + ".tmp.npz", x0=x[0], x1=x[1], r0=r[0], r1=r[1], D0=D[0], D1=D[1], cell=cell); os.replace(out + ".tmp.npz", out); u, v = side(D[0], 0), side(D[1], 1); pl = lambda e: (e.mean() / L, e.mean(1).std(ddof=1) / np.sqrt(nc) / L); a_, b_ = pl(D[0][0]), pl(D[1][1]); w = np.array([1 / u[1] ** 2, 1 / v[1] ** 2]); m = (w * [u[0], v[0]]).sum() / w.sum()
    print(f"{out} n {D[0][0].size}+{D[1][0].size} E_a {a_[0]:.6f}+-{a_[1]:.6f} E_b {b_[0]:.6f}+-{b_[1]:.6f} plain b-a {b_[0] - a_[0]:+.6f}+-{np.hypot(a_[1], b_[1]):.6f} | reweighted b-a from a {u[0]:+.6f}+-{u[1]:.6f} (share {u[2]:.2f}) from b {v[0]:+.6f}+-{v[1]:.6f} (share {v[2]:.2f}) mean {m:+.6f}+-{w.sum() ** -.5:.6f} t {time.time() - t:.0f}", flush=True)
