"""A short-ranged one-body Hamiltonian whose ground state is the orbital part of a cbf state, so that the state can be put on any torus.
meanfield.py in.npz out.npz lx ly [nel]. Matrix elements are tied by the symmetry of the stripe (tbf.Geo.sym) and cut at |dx| <= 2, |dy| <= range."""
import sys, numpy as np, cbf, tbf, pbf, hubbf as H
from scipy.optimize import minimize
RX, RY = 2, 4
def basis(g, rx=RX, ry=RY):
    """labels (2L, 2L) of the tied elements inside the range, signs, and a key per class that does not depend on the torus"""
    c = tbf.classes(g, freeze=("B", "h0", "J")); lab, sg, l, L = c["O"].copy(), c["gO"], g.lat, g.L; dx, dy = H.offsets(l)
    lab[np.tile((abs(dx) > rx) | (abs(dy) > ry), (2, 2))] = -1; lam = g.lam; keys = {}; i, j = np.nonzero(lab >= 0); si, sj = i // L, j // L; a, b = i % L, j % L
    for k, (p, q) in enumerate(zip(i, j)):                       # canonical member: x = 0 column, first stripe, spin up first
        if si[k] == 0 and l.x[a[k]] == 0 and l.y[a[k]] < lam: keys.setdefault(lab[p, q], []).append(((int(sj[k]), int(l.y[a[k]]), int(dx[a[k], b[k]]), int(dy[a[k], b[k]])), float(sg[p, q])))
    return lab, sg, {k: min(v) for k, v in keys.items()}
def fit(st, iters=300):
    g = st.geo; lab, sg, keys = basis(g); n = lab.max() + 1; S = st.Phi; N = st.N; M = 2 * g.L; use = np.array(sorted(keys)); pos = np.full(n, -1); pos[use] = np.arange(len(use)); P = np.where(lab >= 0, pos[lab], -1); mask = P >= 0; W = lambda x: np.where(mask, np.append(x, 0)[P] * sg, 0.0)
    def f(x):
        h = W(x); h = (h + h.T) / 2; e, v = np.linalg.eigh(h); e[N:] += 1e-9; o, u = v[:, :N], v[:, N:]; A = S.T @ o; s, ld = np.linalg.slogdet(A); K = np.linalg.solve(A, S.T @ u) / (e[:N, None] - e[None, N:]); G = -2 * u @ K.T @ o.T; G = (G + G.T) / 2
        return -2 * ld, np.bincount(P[mask], (G * sg)[mask], len(use))
    y = g.lat.y + .5; q = np.pi / g.lam; H0 = np.kron(np.eye(2), -pbf.hop(g.lat) + np.diag(.3 * np.cos(2 * q * y))); m = np.diag(.5 * st.prof * abs(np.sin(q * y))); H0[:g.L, g.L:] += m; H0[g.L:, :g.L] += m
    x0 = np.bincount(P[mask], (H0 * sg)[mask], len(use)) / np.bincount(P[mask], minlength=len(use)); best = minimize(f, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=iters)); print("parameters", len(use), "-log overlap^2: start", round(f(x0)[0], 3), "fitted", round(best.fun, 4)); return {keys[k][0]: best.x[pos[k]] * keys[k][1] for k in use}
def orbitals(par, G, N, even=False, counts=None):
    """lowest N states; even=True fills the same number at every momentum along x, as an insulating stripe has it (needed at 16 sites across); counts: see by_momentum"""
    lab, sg, keys = basis(G); x = np.zeros(lab.max() + 2)
    for k, (key, s) in keys.items():
        assert key in par, key
        x[k] = par[key] * s
    h = np.where(lab >= 0, x[lab] * sg, 0.0); h = (h + h.T) / 2
    if even or counts is not None: return by_momentum(h, G, N, counts=counts)
    e, v = np.linalg.eigh(h); print("gap", round(e[N] - e[N - 1], 4), "band width", round(e[-1] - e[0], 2)); return v[:, :N]
def by_momentum(h, G, N, full=False, counts=None):
    """occupied states of h, momentum by momentum along x; the translation also flips the in-plane moment, so spin down carries (-1)^x.
    counts: electrons at momenta 0 to lx / 2 (each of q and -q); None: N / lx everywhere, as in an insulating stripe; "global": filled by energy, for partly filled stripes"""
    lx = G.lx; x = np.tile(G.lat.x, 2); sg = np.where(np.arange(2 * G.L) < G.L, 1.0, (-1.0) ** x); y = np.tile(G.lat.y, 2) + G.ly * (np.arange(2 * G.L) // G.L); out = []; gaps = []; emp = []; eo = []; eu = []; sec = []
    for q in range(lx // 2 + 1):                                  # momenta q and -q together, so the orbitals stay real
        k = 2 * np.pi * q / lx; f = [np.cos(k * np.arange(lx))] + ([np.sin(k * np.arange(lx))] if q % (lx // 2) else []); B = np.zeros((2 * G.L, 2 * G.ly * len(f)))
        for i, g in enumerate(f): B[np.arange(2 * G.L), y + 2 * G.ly * i] = sg * g[x] / np.linalg.norm(g)
        sec.append((B, len(f), *np.linalg.eigh(B.T @ h @ B)))
    if counts is None: assert N % lx == 0; counts = [N // lx] * len(sec)
    elif isinstance(counts, str): counts = filled(sec, N)
    for (B, d, e, v), n in zip(sec, counts): m = n * d; out.append(B @ v[:, :m]); emp.append(B @ v[:, m:]); eo.append(e[:m]); eu.append(e[m:]); gaps.append((e[m - 1], e[m]))
    assert sum(len(e) for e in eo) == N
    if full: return np.concatenate(out, 1), np.concatenate(emp, 1), np.concatenate(eo), np.concatenate(eu), counts
    print("electrons per momentum", counts, "smallest direct gap", round(min(b - a for a, b in gaps), 4), "indirect", round(min(b for _, b in gaps) - max(a for a, _ in gaps), 4)); return np.concatenate(out, 1)
def filled(sec, N):
    """electrons per momentum of the N lowest states, whole +-q pairs only: if the last level cannot be filled exactly, the closest filling in energy"""
    lev = sorted((e, d, q) for q, (_, d, es, _) in enumerate(sec) for e in es[::d]); n = [0] * len(sec); left = N
    for e, d, q in lev:
        if d <= left: n[q] += 1; left -= d
        if not left: return n
def parameters(h, G):
    """parameters (as fit returns them) of a one-body matrix h that has the symmetry of the stripe and only elements within the range"""
    lab, sg, keys = basis(G); par = {}
    for k, (key, s) in keys.items(): i, j = np.argwhere(lab == k)[0]; par[key] = float((h[i, j] + h[j, i]) / 2 * sg[i, j] * s)
    return par
def tables(st, G, P=None):
    """hopping and pair factors by displacement; the largest old distances are reused beyond the old size. P: number of empty and doubly occupied sites on the old cell; on the tilted
    cell the doublon-hole factor then loses its tail v0, which acts as a field v0 P on every such site and goes to the diagonal (as in pcarry.py)"""
    g = st.geo; old = {}
    for (a, c), v in zip(pbf.disp(g.lx, g.ly, g.rb), st.b): old[(a, c)] = v
    b = []
    for a, c in pbf.disp(G.lx, G.ly, G.rb): a, c = map(int, H.near(G.lx, G.ly, a, c)); share = (.5 if 2 * abs(a) == g.lx and G.lx > g.lx else 1.0); b.append(old.get((a % g.lx, c % g.ly), 0.0) * share * (2 * abs(a) <= g.lx))
    o, l = g.lat, G.lat; d = lambda q, z, n: np.minimum((getattr(q, z)[None] - getattr(q, z)[:, None]) % n, (getattr(q, z)[:, None] - getattr(q, z)[None]) % n); hx, hy = g.lx // 2, g.ly // 2; X, Y = np.minimum(d(l, "x", G.lx), hx), np.minimum(d(l, "y", G.ly), hy); k = {}
    for q in "wuv": m = np.zeros((hx + 1, hy + 1)); m[d(o, "x", g.lx), d(o, "y", g.ly)] = getattr(st, q); k[q] = (m - m[-1, -1] * (q != "v"))[X, Y]
    if (G.lx, G.ly) in H.SKEW:                                   # average over equally short images
        w, X, Y = H.images(G.lx, G.ly, l.x[None] - l.x[:, None], l.y[None] - l.y[:, None]); X, Y = np.minimum(abs(X), hx), np.minimum(abs(Y), hy)
        for q in "wuv": m = np.zeros((hx + 1, hy + 1)); m[d(o, "x", g.lx), d(o, "y", g.ly)] = getattr(st, q); t = m[-1, -1] if q != "v" or P is not None else 0; k[q] = (w * (m - t)[X, Y]).sum(0) + (np.eye(G.L) * 2 * t * P if q == "v" and P is not None else 0)
    return np.array(b), k
if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[1]); lx, ly = map(int, sys.argv[3:5]); N = int(sys.argv[5]) if len(sys.argv) > 5 else st.N * lx * ly // st.geo.L; par = fit(st); G = cbf.Geo(lx, ly, st.geo.lam, 0, st.geo.rb); b, k = tables(st, G)
    cbf.State(G, N, orbitals(par, G, N), b, U=st.U, t2=st.t2, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")}).save(sys.argv[2], it=0)
