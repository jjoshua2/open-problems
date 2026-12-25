"""Carry a cbf state to a larger torus, both sides even and ly a multiple of the spin period: cbf_transfer.py in.npz out.npz ly [lx]. The occupied projector is cut at half the old size
and its lowest states refilled at the same density; pair factors are clamped at the largest old distance; the local tables carry over unchanged."""
import sys, numpy as np, cbf
def extend(st, ly, lx=None, b=None, pair=None):
    g = st.geo; lx = lx or g.lx; assert lx % 2 == 0; G = cbf.Geo(lx, ly, g.lam, 0, g.rb); o, l = g.lat, G.lat; L, M = g.L, G.L; assert ly % (2 * g.lam) == 0 and g.ly % (2 * g.lam) == 0
    P = st.Phi @ np.linalg.pinv(st.Phi); half, hx = g.ly // 2, g.lx // 2; dy = (l.y[None] - l.y[:, None] + ly // 2) % ly - ly // 2; dx = (l.x[None] - l.x[:, None] + lx // 2) % lx - lx // 2; cut = lambda a, h, same: np.ones(a.shape) if same else np.where(abs(a) < h, 1.0, np.where(abs(a) == h, .5, 0.0)); wt = cut(dy, half, ly == g.ly) * cut(dx, hx, lx == g.lx); i = np.broadcast_to((l.x % g.lx * g.ly + l.y % g.ly)[:, None], (M, M)); j = (l.x[:, None] + dx) % g.lx * g.ly + (l.y[:, None] + dy) % g.ly      # partner at the same displacement, so any multiple of the stripe period works
    h = np.block([[P[i + s * L, j + t * L] * wt for t in (0, 1)] for s in (0, 1)]); N = st.N * M // L; e, v = np.linalg.eigh(-(h + h.T) / 2); print("occupations around the cut", -e[N - 2:N + 2].round(3))
    ax = lambda q: np.minimum((q.x[None] - q.x[:, None]) % q.lx, (q.x[:, None] - q.x[None]) % q.lx); ay = lambda q: np.minimum((q.y[None] - q.y[:, None]) % q.ly, (q.y[:, None] - q.y[None]) % q.ly); X, Y = np.minimum(ax(l), hx), np.minimum(ay(l), half); A, B = ax(o), ay(o); k = {}
    for q in "wuv": m = np.zeros((o.lx // 2 + 1, half + 1)); m[A, B] = getattr(st, q); m = m - (m[-1, -1] if q != "v" else 0); k[q] = m[X, Y]
    return cbf.State(G, N, v[:, :N], st.b if b is None else b, U=st.U, t2=st.t2, **(pair or k), **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__": st, _ = cbf.load(sys.argv[1]); extend(st, *map(int, sys.argv[3:])).save(sys.argv[2], it=0)
