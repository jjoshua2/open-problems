"""Give a wider cell what training with the response did on a narrow one: rwiden.py wide0.npz small0.npz small1.npz out.npz [factor on the response]
wide0 = widen(small0) (widen.py), small1 = small0 after training. As rgrow.py, but the change is applied by displacement along both directions, with half weight at the largest one; both widths are even."""
import sys, numpy as np, cbf, meanfield, rgrow
def step(l, g): return (l.x[None] - l.x[:, None] + g.lx // 2) % g.lx - g.lx // 2, (l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2
def widen(B, s0, s1):
    g, h = B.geo, s1.geo; l, L, M = g.lat, h.L, g.L; k = {q: getattr(B, q) + getattr(s1, q) - getattr(s0, q) for q in ("f0", "fm", "hop", "kap", "ja")}; dx, dy = step(l, g); hx, hy = h.lx // 2, h.ly // 2
    (b1, t1), (b0, t0) = meanfield.tables(s1, g), meanfield.tables(s0, g); k["b"] = B.b + np.array(b1) - np.array(b0); k.update({q: getattr(B, q) + t1[q] - t0[q] for q in t1})
    P0 = s0.Phi @ np.linalg.pinv(s0.Phi); Y = s1.Phi @ np.linalg.solve(s0.Phi.T @ s1.Phi, s0.Phi.T) - P0; wt = lambda d, m: np.where(abs(d) < m, 1.0, np.where(abs(d) == m, .5, 0.0)); w = wt(dx, hx) * wt(dy, hy)
    X, Z = l.x, l.y % h.ly; i = np.broadcast_to(((X % h.lx) * h.ly + Z)[:, None], (M, M)); j = ((X[:, None] % h.lx + dx) % h.lx) * h.ly + (Z[:, None] + dy) % h.ly
    print("orbital change by distance across", [round(float(abs(np.where(abs(dx) == t, Y[i, j], 0)).max()), 4) for t in range(hx + 1)]); Y2 = np.block([[Y[i + s * L, j + t * L] * w for t in (0, 1)] for s in (0, 1)]); return cbf.State(g, B.N, np.linalg.qr(B.Phi + Y2 @ B.Phi)[0], k.pop("b"), U=B.U, t2=B.t2, prof=B.prof, **k)
if __name__ == "__main__":
    B, _ = cbf.load(sys.argv[1]); s0, _ = cbf.load(sys.argv[2]); s1, d = cbf.load(sys.argv[3]); st = widen(B, s0, s1); f = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    c, c0 = rgrow.response(d, st.geo.L / s1.geo.L, (st.geo.lam + 1) // 2, f); st.save(sys.argv[4], coef=c, c0=c0, tau=d["tau"], diag=d["diag"])
