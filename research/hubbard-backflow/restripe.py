"""Give a trained cbf state another stripe period, length or t': restripe.py in.npz out.npz lx ly nel lam [t2 [n0,n1,n2,n3]] (n: electrons per momentum along x). The elements of the occupied projector (or of a one-body Hamiltonian fitted to it, fit) are
followed along the phase of the stripe, and its lowest states on the new cell are filled. Tables and pair factors carry over by displacement."""
import sys, numpy as np, cbf, meanfield as MF
def matrix(par, G, rx, ry):
    lab, sg, keys = MF.basis(G, rx, ry); x = np.zeros(lab.max() + 2)
    for k, (key, s) in keys.items(): x[k] = par.get(key, 0.0) * s
    h = np.where(lab >= 0, x[lab] * sg, 0.0); return (h + h.T) / 2
def fit(st, rx=3, ry=6, iters=600):
    b0 = MF.basis; MF.basis = lambda g, a=rx, b=ry: b0(g, a, b)
    try: return matrix(MF.fit(st, iters), st.geo, rx, ry)
    finally: MF.basis = b0
def follow(h, g, G, rx=3, ry=6):
    """h on the cell g read at the same stripe phase on the cell G; the element between spins carries (-1)^(x+y) and changes sign with the domain"""
    L, M = g.L, G.L; l, m = g.lat, G.lat; out = np.zeros((2 * M, 2 * M)); src = (m.y + .5) * g.lam / G.lam - .5 if G.lam < G.ly else np.full(M, g.lam / 2 - .5); lo = np.floor(src).astype(int); w = src - lo
    for dx in range(-rx + (rx * 2 == G.lx), rx + 1):
        for dy in range(-ry, ry + 1):
            j = (m.x + dx) % G.lx * G.ly + (m.y + dy) % G.ly; i = np.arange(M)
            for s in (0, 1):
                for t in (0, 1):
                    v = 0
                    for r, f in ((lo, 1 - w), (lo + 1, w)):
                        a = m.x % g.lx * g.ly + r % g.ly; b = (m.x + dx) % g.lx * g.ly + (r + dy) % g.ly; q = h[a + s * L, b + t * L]
                        v = v + f * (q * (-1.0) ** (m.x + r) if s != t else q)
                    out[i + s * M, j + t * M] += v * ((-1.0) ** (m.x + m.y) if s != t else 1.0)
    return (out + out.T) / 2
def by_momentum(h, G, counts):
    """lowest states of h at each momentum along x (the translation also flips the in-plane moment, so spin down carries (-1)^x); counts = electrons at 0, 1, .., lx/2, the same at -k.
    Prints the last filled and first empty level of each, so an open shell shows."""
    lx, ly, L = G.lx, G.ly, G.L; x = np.tile(G.lat.x, 2); y = np.tile(G.lat.y, 2) + ly * (np.arange(2 * L) // L); sg = np.where(np.arange(2 * L) < L, 1.0, (-1.0) ** x); out = []; txt = []
    for q, n in enumerate(counts):
        k = 2 * np.pi * q / lx; f = [np.cos(k * np.arange(lx))] + ([np.sin(k * np.arange(lx))] if q % (lx // 2) else []); B = np.zeros((2 * L, 2 * ly * len(f)))
        for i, g in enumerate(f): B[np.arange(2 * L), y + 2 * ly * i] = sg * g[x] / np.linalg.norm(g)
        e, v = np.linalg.eigh(B.T @ h @ B); m = n * len(f); out.append(B @ v[:, :m]); txt.append(f"{n}: {e[m - 1]:.3f}|{e[m]:.3f}")
    print("filled|empty", "  ".join(txt), "OPEN SHELL" if any(abs(np.subtract(*map(float, t.split(": ")[1].split("|")))) < 2e-3 for t in txt) else ""); return np.concatenate(out, 1)
def make(st, lx, ly, nel, lam, t2, h=None, ry=9, counts=None):
    P = st.Phi @ np.linalg.pinv(st.Phi); h = -P if h is None else h; ry = min(ry, st.geo.ly // 2 - 1); G = cbf.Geo(lx, ly, lam, 0, st.geo.rb); h = follow(h, st.geo, G, 3, ry); b, k = MF.tables(st, G)
    if counts is None: e, v = np.linalg.eigh(h); print("levels around the filling", e[nel - 5:nel + 5].round(3)); F = v[:, :nel]
    else: F = by_momentum(h, G, counts); assert F.shape[1] == nel, F.shape
    return cbf.State(G, nel, F, b, U=st.U, t2=t2, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[1]); a = sys.argv[3:]; make(st, *map(int, a[:4]), float(a[4]) if len(a) > 4 else st.t2, counts=[int(q) for q in a[5].split(',')] if len(a) > 5 else None).save(sys.argv[2], it=0)
