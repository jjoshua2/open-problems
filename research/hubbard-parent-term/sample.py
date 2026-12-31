"""samples of psi1 = psi0 (c0 + C.f) with the eight kinds of hops of H on psi0 as separate terms: sample.py state.npz out.npz minutes chains burn seed hops_per_sample
saved, divided by phi: f (response features, 1, g_0..7, docc) and fh (H on f psi0, over psi0); docc = U x doublons"""
import sys, time, ctypes, os, numpy as np; sys.path.insert(0, "/tmp/w2"); import ppf, prf, factor, hubbf as H
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libhops.so")); P = H.P
s, d = ppf.load(sys.argv[1]); out, mins, nc, burn, seed = sys.argv[2], float(sys.argv[3]), *map(int, sys.argv[4:7]); KS = int(sys.argv[7]); G = np.random.default_rng(seed); L = s.geo.L; R = prf.Resp(s); C, c0 = d["coef"], float(d["c0"])
def groups(X, V=None): X = np.ascontiguousarray(X, np.int8); n = len(X); g = np.zeros((n, 8)); l = np.zeros(n); sg = np.zeros(n, np.int32); p = s.b.pars(); bad = lib.pgroups(ctypes.byref(p), P(s.F), n, P(X), P(g), P(l), P(sg), P(V)); return np.c_[g, s.U * (X == 3).sum(1)], l, sg
def ev(X, eloc=False): r = s.evaluate(X, eloc=False); return r[0], r[1], r[2]
x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); r = H.seeds(nc, seed); t = time.time(); R.run(C, c0, x, r, burn=burn, ns=0, eloc=False); F, Hf, E = [], [], []; k = 0
while time.time() - t < 60 * mins:
    R.run(C, c0, x, r, burn=3, ns=0, eloc=False); f, h, e, *_ = R.feat(x); V = np.zeros((nc, 16 * L)); g, l0, s0 = groups(x, V); assert abs(g.sum(1) - e).max() < 1e-6 * L; a = abs(V); nz = a > 0; pr = np.where(nz, .12, 0) + a / a.max(1, keepdims=True); lo, hi = np.zeros((nc, 1)), np.full((nc, 1), 50.)
    for _ in range(40): mid = (lo + hi) / 2; big = np.minimum(1, mid * pr).sum(1, keepdims=True) > KS; hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    pr = np.minimum(1, hi * pr); z0, pick = np.nonzero(G.random(pr.shape) < pr); a_, rest = np.divmod(pick, 8); far, i_ = np.divmod(a_, L); d_, bit = np.divmod(rest, 2); j_ = np.stack([s.geo.nn, s.b.dg])[far, i_, d_]; Y = x[z0].copy(); n_ = np.arange(len(pick)); Y[n_, i_] ^= (bit + 1).astype(np.int8); Y[n_, j_] ^= (bit + 1).astype(np.int8)
    gy = groups(Y)[0]; med = np.median(g, 0) if k == 0 else med; hg = g[:, 8:] * g + (e - g[:, 8])[:, None] * med; np.add.at(hg, z0, (V[z0, pick] / pr[z0, pick])[:, None] * (gy - med))
    if os.environ.get("TEST"): ex = factor.table(s, x); print("exact", np.round([(ex[2][q] * ex[0][q] + ex[3][q][0] @ ex[3][q][1]) / L ** 2 for q in range(nc)], 5)); print("here ", np.round(hg.sum(1) / L ** 2, 5), "moves", len(pick) / nc, nz.sum() / nc)
    p = c0 + f @ C; k += 1
    F.append(np.c_[f, np.ones(nc), g] / p[:, None]); Hf.append(np.c_[h, e, hg] / p[:, None]); E.append((c0 * e + h @ C) / p); print(k, round(time.time() - t, 1), np.mean(E) / L, flush=True)
    np.savez(out, f=np.concatenate(F).astype(np.float32), fh=np.concatenate(Hf).astype(np.float32), e=np.concatenate(E), ch=np.tile(np.arange(nc), len(E)), L=L, ncl=R.ncl)
