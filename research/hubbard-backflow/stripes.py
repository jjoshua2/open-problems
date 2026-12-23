"""Carry a cbf state to another stripe period and torus: stripes.py in.npz out.npz lx ly lam [nel]. The one-body Hamiltonian behind the orbitals (meanfield.fit) is read as a function
of the stripe phase of the bond centre, (y + 1/2 + dy/2) / lam, by trigonometric interpolation, and evaluated at the new period. Local tables and pair factors carry over."""
import os, pickle, sys, numpy as np, cbf, meanfield as mf
RX, RY = mf.RX, mf.RY
def bonds(st, cache=None):
    """h[s][dx + RX, dy + RY, y]: elements from (0, y, up) to (dx, y + dy, s), for one magnetic period 2 lam, with the stagger (-1)^y taken out of s = 1"""
    if cache and os.path.exists(cache): return pickle.load(open(cache, "rb"))
    g = st.geo; par = mf.fit(st); lab, sg, keys = mf.basis(g); x = np.zeros(lab.max() + 2)
    for k, (key, s) in keys.items(): x[k] = par[key] * s
    W = np.where(lab >= 0, x[lab] * sg, 0.0); W = (W + W.T) / 2; y = np.arange(2 * g.lam); h = np.zeros((2, 2 * RX + 1, 2 * RY + 1, len(y)))
    for a in range(-RX, RX + 1):
        for c in range(-RY, RY + 1): j = (a % g.lx) * g.ly + (y + c) % g.ly; h[0, a + RX, c + RY] = W[y % g.ly, j]; h[1, a + RX, c + RY] = W[y % g.ly, g.L + j] * (-1.0) ** y
    if cache: pickle.dump((g.lam, h), open(cache, "wb"))
    return g.lam, h
def hamiltonian(lam0, h, G):
    """the same bonds on the torus G with period G.lam"""
    n = 2 * lam0; f = np.fft.fft(h, axis=-1) / n; k = np.fft.fftfreq(n, 1 / n); l = G.lat; L = G.L; H = np.zeros((2 * L, 2 * L)); I = np.arange(L)
    for a in range(-RX, RX + 1):
        for c in range(-RY, RY + 1):
            y0 = (l.y + .5 + c / 2) / G.lam * lam0 - .5 - c / 2; e = np.exp(2j * np.pi * y0[:, None] * k / n); j = G.S(l.x + a, l.y + c)
            v = (e @ f[0, a + RX, c + RY]).real; H[I, j] += v; H[L + I, L + j] += v; v = (e @ f[1, a + RX, c + RY]).real * (-1.0) ** (l.x + l.y); H[I, L + j] += v; H[L + I, j] += v
    return (H + H.T) / 2
def symmetrise(H, G):
    for _ in range(3):
        for m, sw, neg in G.sym: q = np.concatenate([m + G.L * sw, m + G.L * (1 - sw)]); s = np.repeat([1.0, -1.0 if neg else 1.0], G.L); A = H[np.ix_(q, q)] * s[:, None] * s; H = (H + A) / 2
    return H
def carry(st, lx, ly, lam, nel=None, cache=None):
    N = nel or st.N * lx * ly // st.geo.L; G = cbf.Geo(lx, ly, lam, 0, st.geo.rb); H = hamiltonian(*bonds(st, cache), G); e, v = np.linalg.eigh(H); r = np.linalg.eigvalsh(symmetrise(H, G))
    if e[N] - e[N - 1] < 1e-3:                               # open shell: a weak standing wave picks real, reflection-even combinations of the degenerate +-k orbitals; it breaks the stripe translation
        x, y = np.tile(G.lat.x, 2), np.tile(G.lat.y + .5, 2); wave = lambda p, m: H + np.diag(.02 * np.cos(2 * np.pi * p * x / lx) * np.cos(2 * np.pi * m * y / ly)); T = [(np.diff(np.linalg.eigvalsh(wave(p, m))[N - 1:N + 1])[0], p, m) for p in range(lx // 2 + 1) for m in range(ly // 2 + 1)]
        gap, p, m = max(T); print("open shell, split by the wave", (p, m), "gap", round(gap, 4)); e, v = np.linalg.eigh(wave(p, m))
    print(f"{lx}x{ly} lam {lam} N {N} gap {e[N] - e[N - 1]:.4f} symmetry defect {abs(e - r).max():.1e}"); b, k = mf.tables(st, G)
    return cbf.State(G, N, v[:, :N], b, U=st.U, t2=st.t2, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__": st, _ = cbf.load(sys.argv[1]); carry(st, *map(int, sys.argv[3:]), cache=sys.argv[1] + ".bonds.pkl").save(sys.argv[2], it=0)
