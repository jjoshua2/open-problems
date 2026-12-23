"""Carry a cbf state to a torus that is longer along the stripe modulation: transfer.py in.npz out.npz ly. The occupied projector is cut at half the old length
and its lowest states refilled at the same density; pair factors are clamped at the largest old distance; the local tables carry over unchanged."""
import sys, numpy as np, cbf
def extend(st, ly):
    g = st.geo; G = cbf.Geo(g.lx, ly, g.lam, 0, g.rb); o, l = g.lat, G.lat; L, M = g.L, G.L; assert ly % (2 * g.lam) == 0 and g.ly % (2 * g.lam) == 0
    P = st.Phi @ np.linalg.pinv(st.Phi); half = g.ly // 2; dy = (l.y[None] - l.y[:, None] + ly // 2) % ly - ly // 2; wt = np.where(abs(dy) < half, 1.0, np.where(abs(dy) == half, .5, 0.0)); i = np.broadcast_to((l.x * g.ly + l.y % g.ly)[:, None], (M, M)); j = l.x[None] * g.ly + (l.y[:, None] + dy) % g.ly      # partner at the same displacement, so any multiple of the stripe period works
    h = np.block([[P[i + s * L, j + t * L] * wt for t in (0, 1)] for s in (0, 1)]); N = st.N * ly // g.ly; e, v = np.linalg.eigh(-(h + h.T) / 2); print("occupations around the cut", -e[N - 2:N + 2].round(3))
    ax = lambda q: np.minimum((q.x[None] - q.x[:, None]) % q.lx, (q.x[:, None] - q.x[None]) % q.lx); ay = lambda q: np.minimum((q.y[None] - q.y[:, None]) % q.ly, (q.y[:, None] - q.y[None]) % q.ly); X, Y = ax(l), np.minimum(ay(l), half); A, B = ax(o), ay(o); k = {}
    for q in "wuv": m = np.zeros((o.lx // 2 + 1, half + 1)); m[A, B] = getattr(st, q); m = m - (m[-1, -1] if q != "v" else 0); k[q] = m[X, Y]
    return cbf.State(G, N, v[:, :N], st.b, U=st.U, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__": st, _ = cbf.load(sys.argv[1]); extend(st, int(sys.argv[3])).save(sys.argv[2], it=0)
