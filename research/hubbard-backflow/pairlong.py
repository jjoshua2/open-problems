"""Long-distance singlet pair correlation of determinant or paired states, from moved-pair amplitudes evaluated afresh (slower than pairfar.py but works for both).
pairlong.py state.npz chains samples nref dmin. Mean over bonds at least dmin rows apart of <D+_b D_b'>, D_b = (c_iu c_jd + c_ju c_id) / sqrt 2, with d-wave or equal signs."""
import sys, time, numpy as np, cbf, ppf, hubbf as H
def terms(st, X, rng, nref, dmin):
    """per configuration: mean over nref random moves (i up, j down) -> (k up, l down) between far bonds, scaled to the mean over all pairs of ordered bonds"""
    g = st.geo; L, l, nn = g.L, g.lat, g.nn; sg = np.array([-1, -1, 1, 1.]); a = np.repeat(np.arange(L), 4); b = nn.ravel(); sb = np.tile(sg, L); dy = np.abs((l.y[a][None] - l.y[a][:, None] + g.ly // 2) % g.ly - g.ly // 2) >= dmin; total = dy.sum(); Y = []; W = []; S = []; P = []; up, dn = X & 1, X >> 1
    for n, x in enumerate(X):
        s, t = np.flatnonzero(up[n, a] * dn[n, b]), np.flatnonzero((1 - up[n, a]) * (1 - dn[n, b])); m = dy[np.ix_(s, t)]; c = np.flatnonzero(m)
        if not len(c): Y.append(np.tile(x, (nref, 1))); W.append(0.0); P.append(np.ones(nref)); S.append(np.ones(nref)); continue
        q = rng.choice(c, nref); p, r = s[q // len(t)], t[q % len(t)]; i, j, k, o = a[p], b[p], a[r], b[r]
        y = np.tile(x, (nref, 1)); z = np.arange(nref); y[z, i] ^= 1; y[z, k] ^= 1; y[z, j] ^= 2; y[z, o] ^= 2; cu, cd = np.concatenate([[0], np.cumsum(up[n])]), np.concatenate([[0], np.cumsum(dn[n])])
        f = lambda c, u, v: c[np.maximum(u, v)] - c[np.minimum(u, v) + 1]; P.append((-1.0) ** (f(cu, i, k) + f(cd, j, o))); Y.append(y); W.append(len(c) / total); S.append(sb[p] * sb[r])
    _, l0, s0, *_ = st.evaluate(X, eloc=False); _, l1, s1, *_ = st.evaluate(np.concatenate(Y), eloc=False); R = (np.exp(l1.reshape(len(X), nref) - l0[:, None]) * s1.reshape(len(X), nref) * s0[:, None]) * np.array(P) * np.array(W)[:, None] * 2
    return (R * np.array(S)).mean(1), R.mean(1)
if __name__ == "__main__":
    path = sys.argv[1]; nc, ns, nref, dmin = map(int, sys.argv[2:6]); d = dict(np.load(path)); st = (ppf if "F" in d else cbf).load(path)[0]; L = st.geo.L; x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); t = time.time(); oc, *_ = st.run(x, H.seeds(nc, 555), burn=30, ns=ns, thin=4, every=8, eloc=False); t1 = time.time()
    A = terms(st, oc.reshape(-1, L), np.random.default_rng(6), nref, dmin); print(path, "rows apart >=", dmin, "samples", nc * ns, "x", nref, f"[{t1 - t:.0f}s + {time.time() - t1:.0f}s]")
    for k, a in zip(("d-wave", "equal signs"), A):
        for c in (np.inf, .1, .03): v = np.clip(a, -c, c).reshape(ns, nc).mean(0); print(f"   {k:12s} cut at {c:g}: {v.mean(): .2e} +- {v.std(ddof=1) / nc ** .5:.1e}  touched {(np.abs(a) > c).mean():.4f}", flush=True)
