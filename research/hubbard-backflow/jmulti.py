"""Several fits carried to one cell without training, on common samples of the first: jmulti.py lx,ly,nup out.npz seed chains per burn ref.npz other.npz ...
Keeps every local energy and log|psi_other / psi_ref|; resumable; jreport.py turns the files into differences."""
import sys, os, time, numpy as np, hubbf as H, pbf, joint as J
cell = tuple(map(int, sys.argv[1].split(","))); out = sys.argv[2]; seed, nc, per, burn = map(int, sys.argv[3:7]); files = sys.argv[7:]
c = J.Cell(J.Ref(), *cell); S = [J.build(c, f) for f in files]; L = c.L; m = len(S)
if os.path.exists(out): d = np.load(out); x, r, E, W = d["x"], d["r"], d["E"], d["W"]; assert list(d["files"]) == files
else: x = H.random_conf(c.g.lat, nc, c.nup, c.nup, seed); r = H.seeds(nc, seed); S[0].run(x, r, seeded=False, burn=burn, single=True, eloc=False); E = W = np.empty((m, nc, 0))
while E.shape[2] < per:
    t = time.time(); oc, _, _, _ = S[0].run(x, r, ns=4, thin=3, single=True, eloc=False); conf = oc.reshape(-1, L).copy(); q = [s.evaluate(conf)[:2] for s in S]; e = np.stack([a.reshape(4, nc).T for a, _ in q]); w = np.stack([(b - q[0][1]).reshape(4, nc).T for _, b in q]); E, W = np.concatenate([E, e], 2), np.concatenate([W, w], 2)
    np.savez(out + ".tmp.npz", x=x, r=r, E=E, W=W, files=files, cell=cell); os.replace(out + ".tmp.npz", out); a = E[0]; n = a.shape[1] // 2; h = np.concatenate([a[:, :n], a[:, n:2 * n]]); R = np.sqrt((n - 1) / n + h.mean(1).var(ddof=1) / h.var(1, ddof=1).mean()) if n > 1 else 0
    print(f"{out} samples {a.size} E_ref {a.mean() / L:.6f}+-{a.mean(1).std(ddof=1) / np.sqrt(nc) / L:.6f} R-hat {R:.4f} t {time.time() - t:.0f}", flush=True)
