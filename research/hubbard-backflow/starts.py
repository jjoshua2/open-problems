"""Starting states with a chosen order and the tables of a trained state: starts.py tables.npz out.npz lx ly nel lam amp m [fmscale]. lam = 1 is the plain antiferromagnet, amp the charge field, m the moment field."""
import sys, numpy as np, cbf, tbf, pbf
def make(src, lx, ly, nel, lam, amp, m, fms=1.0, U=None, tau=0.4):
    import meanfield as mf
    s, _ = cbf.load(src); g = cbf.Geo(lx, ly, lam, 0, s.geo.rb); l, L = g.lat, g.L; y = l.y + .5; A = pbf.hop(l); X = pbf.expA(A, tau / 2); prof = (-1.0) ** (l.x + l.y) * (np.sign(np.sin(np.pi * y / lam)) if lam > 1 else 1); env = np.abs(np.sin(np.pi * y / lam)) if lam > 1 else np.ones(L)
    F = np.kron(np.eye(2), -A + np.diag(amp * np.cos(2 * np.pi * y / lam) if lam > 1 else np.zeros(L))); mom = np.diag(m * prof * env); F[:L, L:] += mom; F[L:, :L] += mom; e, v = np.linalg.eigh(F); print("gap", (e[nel] - e[nel - 1]).round(4)); b, k = mf.tables(s, g)
    return cbf.State(g, nel, np.linalg.qr(np.kron(np.eye(2), X) @ v[:, :nel])[0], b, U=U or s.U, prof=prof, **k, **{q: getattr(s, q) for q in ("f0", "hop", "kap", "ja")}, fm=fms * s.fm)
if __name__ == "__main__": a = sys.argv; make(a[1], *map(int, a[3:7]), *map(float, a[7:])).save(a[2], it=0)
