"""Starting state of a cbf run with next-neighbour hopping: tpstart.py out.npz lx ly nel lam U t2 [--tables from.npz] [--amp --mom --tau --u --center].
Orbitals: a bond-centred mean-field stripe of charge period lam with t' in the bands, propagated by tau / 2. Tables and pair factors: zero apart from the onsite field, or taken from a trained state."""
import argparse, numpy as np, cbf, hubbf as H, pbf, meanfield as MF
def bands(l, t2): A = pbf.hop(l); D = cbf.diag(l); B = np.zeros_like(A); [np.add.at(B, (np.arange(l.L), D[:, d]), 1.0) for d in range(4)]; return A + t2 * B
def make(lx, ly, nel, lam, U, t2, tables=None, amp=.5, mom=1.0, tau=.4, u=1.2, rb=4):
    g = cbf.Geo(lx, ly, lam, 0, rb); l, L = g.lat, g.L; K = bands(l, t2); y = l.y + .5; q = 2 * np.pi / lam; X = pbf.expA(K, tau / 2)
    F = np.kron(np.eye(2), -K + np.diag(amp * np.cos(q * y))); m = np.diag(mom * (-1.0) ** (l.x + l.y) * np.sin(q * y / 2)); F[:L, L:] += m; F[L:, :L] += m; e, v = np.linalg.eigh(F); gap = e[nel] - e[nel - 1]
    if tables is None:
        P = np.linalg.qr(np.kron(np.eye(2), X) @ v[:, :nel])[0]; f0 = -u * np.isin(np.arange(1024) % 4, [2, 3]); return cbf.State(g, nel, P, X[0, g.nbB[0]], U=U, t2=t2, f0=f0), gap
    st, _ = cbf.load(tables); b, k = MF.tables(st, g); s = cbf.State(g, nel, np.linalg.qr(np.kron(np.eye(2), X) @ v[:, :nel])[0], b, U=U, t2=t2, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")}); return s, gap
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); A = ap.add_argument; A("out"); [A(k, type=int) for k in ("lx", "ly", "nel", "lam")]; [A(k, type=float) for k in ("U", "t2")]; A("--tables"); [A("--" + k, type=float, default=v) for k, v in dict(amp=.5, mom=1.0, tau=.4, u=1.2).items()]; a = ap.parse_args()
    s, gap = make(a.lx, a.ly, a.nel, a.lam, a.U, a.t2, a.tables, a.amp, a.mom, a.tau, a.u); s.save(a.out, it=0); print(a.out, "gap", round(gap, 4))
