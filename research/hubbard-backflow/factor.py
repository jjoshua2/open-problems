"""The local-energy factor of X-lattice-energy-factor on a Hubbard state, cbf or paired:
  Psi = psi exp(-t a u) (1 - t (1 - a) u),  u = E_L - m,  a = 1 / (1 + (R / q)^2),  R = sum over moves |H(x,x') psi(x') / psi(x)|^2,  m = energy of psi, q = 1.5 x median R.
factor.py state.npz chains samples t,t,... : energy of Psi reweighted from samples of psi, every t on the same samples. Costs one local energy per connected configuration."""
import sys, time, numpy as np, cbf, ppf, hubbf as H
def local(st, X):
    X = np.ascontiguousarray(X, np.int8); r = np.zeros(len(X)); lib = ppf.lib if isinstance(st, ppf.State) else cbf.lib; lib.crr(H.P(r)); e, l, s, _, bad = st.evaluate(X); lib.crr(None); return e, r, l, s
def moves(st, x):
    """connected configurations of one configuration and H(x', x) with the fermion sign (up before down, sites in order)"""
    b = st.b if isinstance(st, ppf.State) else st; g = st.geo; L = g.L; nb = [(g.nn, 1.0)] + ([(b.dg, b.t2)] if b.t2 else []); Y, h = [], []
    for t in (0, 1):
        o = x >> t & 1; c = np.concatenate([[0], np.cumsum(o)])
        for tab, amp in nb:
            i = np.repeat(np.arange(L), 4); j = tab.ravel(); k = (o[i] == 1) & (o[j] == 0); i, j = i[k], j[k]; y = np.tile(x, (len(i), 1)); z = np.arange(len(i)); y[z, i] ^= 1 << t; y[z, j] ^= 1 << t; Y.append(y); h.append(-amp * (-1.0) ** (c[np.maximum(i, j)] - c[np.minimum(i, j) + 1] + 0 * i - 0))
    return np.concatenate(Y), np.concatenate(h)
def table(st, X, chunk=64):
    """for each sample: E_L, R, diagonal; for its moves: H ratio, E_L, R"""
    e, r, l, s = local(st, X); out = []
    for a in range(0, len(X), chunk):
        q = [moves(st, x) for x in X[a:a + chunk]]; n = np.cumsum([0] + [len(k[1]) for k in q]); ec, rc, lc, sc = local(st, np.concatenate([k[0] for k in q]))
        for z in range(len(q)): c = slice(n[z], n[z + 1]); out.append((q[z][1] * np.exp(lc[c] - l[a + z]) * sc[c] * s[a + z], ec[c], rc[c]))
    return e, r, st.U * (X == 3).sum(1), out
def factor(e, r, m, q, t): u = e - m; a = 1 / (1 + (r / q) ** 2); return np.exp(np.clip(-t * a * u, -50, 50)) * (1 - t * (1 - a) * u)
def energies(T, m, q, t):
    e, r, d, c = T; f = factor(e, r, m, q, t); return np.array([d[i] + (c[i][0] @ factor(c[i][1], c[i][2], m, q, t)) / f[i] for i in range(len(e))]), f ** 2
if __name__ == "__main__":
    path = sys.argv[1]; nc, ns = map(int, sys.argv[2:4]); ts = [float(t) for t in sys.argv[4].split(",")]; d = dict(np.load(path)); st = (ppf if "F" in d else cbf).load(path)[0]; L = st.geo.L; x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy()
    t0 = time.time(); big, oe, *_ = st.run(x, H.seeds(nc, 31), burn=30, ns=max(ns, 8), thin=6); X = big[:ns].reshape(-1, L); m = oe.mean(); T = table(st, X); q = 1.5 * np.median(T[1]); e = T[0]
    print(f"{path} U {st.U:g} samples {len(X)} m {m / L:.5f} q {q:.1f}; from the moves E_L is reproduced to {max(abs(T[2][i] + T[3][i][0].sum() - e[i]) for i in range(len(e))):.1e} [{time.time() - t0:.0f}s]")
    for t in ts:
        E, w = energies(T, m, q, t); k = np.tile(np.arange(nc), ns); B = min(32, nc); g = lambda s: np.array([(w[s] @ E[s]) / w[s].sum(), (w[s] @ E[s]) / w[s].sum() - e[s].mean()]) / L; al = g(np.arange(len(E))); j = np.array([g(np.flatnonzero(k % B != b)) for b in range(B)]); er = ((B - 1) * j.var(0)) ** .5
        print(f"   t {t:.3f}: E {al[0]:.5f} +- {er[0]:.5f}   gain {al[1]:+.5f} +- {er[1]:.5f}   effective share {w.sum() ** 2 / (w @ w) / len(w):.2f}", flush=True)
