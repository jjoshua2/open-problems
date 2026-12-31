"""Energy of a cbf state against a pairing field, every field evaluated on the same configurations.
pairscan.py state.npz chains samples [fields...]. The one-body Hamiltonian is meanfield.fit's, made block diagonal in the trained orbitals, so field 0 is exactly the trained state.
Prints E(field) - E(0) reweighted, and the slope dE/d(field^2) = 2 cov(E_loc, d log psi / d field^2) from the smallest field."""
import sys, time, numpy as np, cbf, ppf, meanfield as mf, hubbf as H
def onebody(st, iters=150):
    par, h = mf.fit(st, iters), None; h = ppf.hamiltonian(par, st.geo); q = np.linalg.qr(st.Phi)[0]; P = q @ q.T; Q = np.eye(len(P)) - P; h = P @ h @ P + Q @ h @ Q; h = (h + h.T) / 2
    a = np.linalg.eigvalsh(q.T @ h @ q); e = np.linalg.eigvalsh(h + 1e3 * P)[:len(h) - st.N]; return h, a, e
def channels(g):
    """pairing fields by name: uniform d-wave, d-wave on the hole-rich rows, on the spin-rich rows, d-wave with opposite sign in neighbouring stripes, and s-wave.
    The opposite-sign one vanishes for some occupied levels, whose pair amplitude would then be infinite, so it carries 3% of the uniform field"""
    lam = g.lam; y = lambda y: y % (2 * lam) + .5; wall = lambda v: abs(np.cos(np.pi * y(v) / lam)); S = lambda v: np.sin(np.pi * y(v) / lam)
    return dict(d=ppf.dwave(g), d_wall=ppf.dwave(g, lambda v: wall(v) ** 2), d_spin=ppf.dwave(g, lambda v: S(v) ** 2), d_anti=ppf.dwave(g, S) + .03 * ppf.dwave(g), s=ppf.swave(g))
if __name__ == "__main__":
    st, D = cbf.load(sys.argv[1]); nc, ns = map(int, sys.argv[2:4]); fields = [float(f) for f in sys.argv[4:]] or [.1, .2, .4]; h, a, e = onebody(st); print(sys.argv[1], "one-body gap", round(e.min() - a.max(), 3), "width", round(e.max() - a.min(), 2), "ordered", e.min() > a.max(), flush=True)
    x = np.tile(D["x"], (nc // len(D["x"]) + 1, 1))[:nc].astype(np.int8).copy(); oc, oe, ol, _ = st.run(x, H.seeds(nc, 77), burn=40, ns=ns, thin=4); X = oc.reshape(-1, st.geo.L); L = st.geo.L
    e0, l0, _, *_ = st.evaluate(X); print("E(0)", e0.mean() / L, "+-", e0.reshape(ns, nc).mean(0).std(ddof=1) / nc ** .5 / L, len(X), "configurations", flush=True); B = 32; blk = np.tile(np.arange(nc) % B, ns)
    for name, S in channels(st.geo).items():
        for f in fields:
            t = time.time(); F, inf = ppf.pairfunction(h, f * S, st.N); r = ppf.State(st, F); e1, l1, *_ = r.evaluate(X); d = l1 - l0; d -= d.mean(); w = np.exp(2 * np.clip(d, -20, 8))
            def est(k): W = w[k]; o = d[k] / f ** 2; return np.array([(W @ e1[k] / W.sum() - e0[k].mean()) / L, 2 * np.mean((e0[k] - e0[k].mean()) * (o - o.mean())) / L])
            al = est(np.arange(len(X))); j = np.array([est(np.flatnonzero(blk != b)) for b in range(B)]); s = ((B - 1) * j.var(0)) ** .5
            print(f"{name:7s} field {f:5.2f}: dE {al[0]*1e3:+8.3f} +- {s[0]*1e3:.3f} mE, slope {al[1]*1e3:+8.3f} +- {s[1]*1e3:.3f} mE per field^2, effective samples {w.sum()**2/(w@w)/len(X):.2f}, gap {inf['gap']:.3f} [{time.time()-t:.1f}s]", flush=True)
