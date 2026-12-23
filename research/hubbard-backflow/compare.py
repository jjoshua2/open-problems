"""Energy difference of two states on the same samples of the first: compare.py a.npz b.npz per   (b reweighted by |psi_b / psi_a|^2; errors from chains)"""
import sys, numpy as np, hubbf as H, pbf
a, d = pbf.load(sys.argv[1]); b, _ = pbf.load(sys.argv[2]); per = int(sys.argv[3]); L = a.geo.L; nc = 128; x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 77); a.run(x, r, seeded=False, burn=15, single=True, eloc=False)
oc, _, _, _ = a.run(x, r, ns=per, thin=3, single=True, eloc=False); c = oc.transpose(1, 0, 2).reshape(-1, L).copy(); ea, la, *_ = a.evaluate(c); eb, lb, *_ = b.evaluate(c); w = 2 * (lb - la); w = np.exp(w - w.max()); W = w.reshape(nc, per); A, B = ea.reshape(nc, per) / L, eb.reshape(nc, per) / L
def diff(k): return (W[k] * B[k]).sum() / W[k].sum() - A[k].mean()
al = np.arange(nc); j = np.array([diff(np.delete(al, q)) for q in al]); print(f"E_a {A.mean():.5f}  E_b - E_a {diff(al):+.6f} +- {np.sqrt((nc - 1) * j.var()):.6f}  effective share of samples {w.sum() ** 2 / (w ** 2).sum() / len(w):.3f}  n {len(w)}")
