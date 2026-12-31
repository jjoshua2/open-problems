"""Bond singlet correlations P(b, b') = <D+_b D_b'>, D_b = (c_iu c_jd - c_id c_ju) / sqrt 2, by distance between the bonds, with the product of one-body density matrices taken off (vertex part).
pairing.py state.npz out.npz chains samples thin burn seed nref rmin"""
import sys, time, numpy as np, cbf, obs, oana, hubbf as H
def main(path, out, nc, ns, thin, burn, seed, nref, rmin, nb=16):
    st, d = cbf.load(path); g = st.geo; L, lx, ly, l, nn = g.L, g.lx, g.ly, g.lat, g.nn; t0 = time.time(); oc, oe, _, _ = obs.sample(st, nc, ns, thin, burn, seed, d.get("x")); DX = (l.x[None] - l.x[:, None] + lx // 2) % lx - lx // 2; DY = (l.y[None] - l.y[:, None] + ly // 2) % ly - ly // 2; R = np.abs(DX) + np.abs(DY); mask = R >= rmin
    a, b = np.nonzero(~np.eye(L, dtype=bool)); pr = np.stack([a, b], 1); G = []; T = []; per = lam = g.lam; X = oc.transpose(1, 0, 2); t1 = time.time()
    for q in np.array_split(np.arange(nc), nb):
        x = np.ascontiguousarray(X[q].reshape(-1, L)); m = len(x); f = obs.green(st, x[:: max(1, m // 64)], pr).mean(0); g_ = np.zeros((2, L, L)); g_[:, b, a] = f.T; o = np.stack([x & 1, x >> 1]).mean(1); g_[:, np.arange(L), np.arange(L)] = o; G.append(g_)
        idd, v = obs.pair(st, x, H.seeds(m, seed * 100 + q[0]), nref, mask); k, be, i = idd.reshape(-1, 3).T; A = np.zeros((L, 4, L, 4)); np.add.at(A, (k, be, i), v.reshape(-1, 4) / (m * nref)); T.append(A.astype(np.float32))
    np.savez(out, geo=[lx, ly, lam], G=np.array(G, np.float32), T=np.array([shrink(t, g) for t in T], np.float32), rmin=rmin, N=st.N, n=nc * ns * nref); print(path, "sampling", round(t1 - t0), "pairs", round(time.time() - t1))
def shrink(t, g):
    """average over x translations and stripe translations: (dx, y, beta, y', alpha) -> keep y in one stripe period"""
    lx, ly, lam = g.lx, g.ly, g.lam; t = t.reshape(lx, ly, 4, lx, ly, 4); t = np.stack([np.mean([t[x, :, :, (x + dx) % lx] for x in range(lx)], 0) for dx in range(lx)]); return np.mean([np.roll(t, (-s, -s), (1, 3))[:, :lam] for s in range(0, ly, lam)], 0)      # (dx, y, beta, y', alpha)
def show(f):
    d = np.load(f); lx, ly, lam = map(int, d["geo"]); g = cbf.Geo(lx, ly, lam, 0, 4); L, nn = g.L, g.nn; G = d["G"]; k, i = np.indices((L, L)); sgn = np.array([-1, -1, 1, 1.])
    def unc(Gm): Gm = (Gm + Gm.transpose(0, 2, 1)) / 2; return shrink(np.stack([[Gm[0][i, k] * Gm[1][nn[i, a], nn[k, b]] for a in range(4)] for b in range(4)]).transpose(2, 0, 3, 1), g)       # (k, beta, i, alpha)
    U = np.array([unc(q) for q in G]); T = d["T"]; dx = np.minimum(np.arange(lx), lx - np.arange(lx)); r = np.abs(np.arange(lam)[:, None] - np.arange(ly)[None]); r = np.minimum(r, ly - r); D = dx[:, None, None] + r[None]; rows = []
    print(f, "2 x mean element, d-wave signs; r = |dx| + |dy| between the up electrons"); W = sgn[:, None, None] * sgn; w4 = lambda t: np.einsum("...dybYa,b,a->...dyY", t, sgn, sgn) / 16 * 2; s4 = lambda t: np.einsum("...dybYa->...dyY", t) / 16 * 2; res = {}
    sel = [("r=%d" % q, D == q) for q in range(int(d["rmin"]), D.max() + 1)] + [("along x at the wall, dx=3", (D == 3) & (r[None] <= 0) & np.isin(np.arange(lam), (0, 7))[None, :, None]), ("far, dy>=5", np.broadcast_to(r[None] >= 5, D.shape)), ("far, dy>=6", np.broadcast_to(r[None] >= 6, D.shape))]
    for name, m in sel:
        p = w4(T)[:, m].mean(1); u = w4(U)[:, m].mean(1); s = s4(T)[:, m].mean(1); su = s4(U)[:, m].mean(1); e = lambda z: z.std(ddof=1) / np.sqrt(len(z)); print(f"{name:26s} d-wave {p.mean(): .6f} +- {e(p):.6f}  product {u.mean(): .6f}  vertex {(p - u).mean(): .6f} +- {e(p - u):.6f} | s-wave {s.mean(): .6f} +- {e(s):.6f} vertex {(s - su).mean(): .6f}")
if __name__ == "__main__":
    if len(sys.argv) > 3: main(*sys.argv[1:3], *map(int, sys.argv[3:10]))
    show(sys.argv[2] if len(sys.argv) > 2 else sys.argv[1])
