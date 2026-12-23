"""Give a trained cbf state another stripe period, length or t': restripe.py in.npz out.npz lx ly nel lam [t2]. The elements of the occupied projector (or of a one-body Hamiltonian fitted to it, fit) are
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
    L, M = g.L, G.L; l, m = g.lat, G.lat; out = np.zeros((2 * M, 2 * M)); src = (m.y + .5) * g.lam / G.lam - .5; lo = np.floor(src).astype(int); w = src - lo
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
def make(st, lx, ly, nel, lam, t2, h=None, ry=9):
    P = st.Phi @ np.linalg.pinv(st.Phi); h = -P if h is None else h; ry = min(ry, st.geo.ly // 2 - 1); G = cbf.Geo(lx, ly, lam, 0, st.geo.rb); e, v = np.linalg.eigh(follow(h, st.geo, G, 3, ry)); print("levels around the filling", e[nel - 5:nel + 5].round(3)); b, k = MF.tables(st, G)
    return cbf.State(G, nel, v[:, :nel], b, U=st.U, t2=t2, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[1]); a = sys.argv[3:]; make(st, *map(int, a[:4]), float(a[4]) if len(a) > 4 else st.t2).save(sys.argv[2], it=0)
