"""Long-distance spin order of determinant or paired states from exchanged spins evaluated afresh: spinlong.py state.npz chains samples nref rmin. Moments lie in the plane, so
M^2 = mean of s_a s_b <SxSx + SySy>(a, b) over sites at least rmin steps apart, s = the state's own sign profile. For a stripe this is the square of the mean moment."""
import sys, numpy as np, cbf, ppf, hubbf as H
def spins(st, X, rng, nref, rmin):
    g = st.geo; b = getattr(st, "b", st) if isinstance(st, ppf.State) else st; L, l = g.L, g.lat; DX = np.abs((l.x[None] - l.x[:, None] + g.lx // 2) % g.lx - g.lx // 2); DY = np.abs((l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2); far = DX + DY >= rmin; Y = []; W = []; P = []; sg = np.sign(b.prof)
    for x in X:
        u, d = np.flatnonzero(x == 1), np.flatnonzero(x == 2); c = np.flatnonzero(far[np.ix_(d, u)]); q = rng.choice(c, nref); a, e = d[q // len(u)], u[q % len(u)]; y = np.tile(x, (nref, 1)); z = np.arange(nref); y[z, a] = 1; y[z, e] = 2
        cu, cd = np.concatenate([[0], np.cumsum(x & 1)]), np.concatenate([[0], np.cumsum(x >> 1)]); f = lambda c: c[np.maximum(a, e)] - c[np.minimum(a, e) + 1]; P.append(-(-1.0) ** (f(cu) + f(cd)) * sg[a] * sg[e]); Y.append(y); W.append(len(c) / far.sum())
    _, l0, s0, *_ = st.evaluate(X, eloc=False); _, l1, s1, *_ = st.evaluate(np.concatenate(Y), eloc=False); return (np.exp(l1.reshape(len(X), nref) - l0[:, None]) * s1.reshape(len(X), nref) * s0[:, None] * np.array(P)).mean(1) * np.array(W)
if __name__ == "__main__":
    path = sys.argv[1]; nc, ns, nref, rmin = map(int, sys.argv[2:6]); d = dict(np.load(path)); st = (ppf if "F" in d else cbf).load(path)[0]; x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); oc, *_ = st.run(x, H.seeds(nc, 556), burn=30, ns=ns, thin=4, every=8, eloc=False)
    v = spins(st, oc.reshape(-1, st.geo.L), np.random.default_rng(6), nref, rmin).reshape(ns, nc).mean(0); m, s = v.mean(), v.std(ddof=1) / nc ** .5; M = np.sqrt(max(m, 0)); print(f"{path} M^2 {m:.4f} +- {s:.4f}, M {M:.3f} +- {s / 2 / max(M, 1e-9):.3f}", flush=True)
