"""The same state on a torus shorter along y: fold.py in.npz out.npz ly. Exact for the orbitals when ly is a multiple of the spin period and the occupied projector is invariant under it: the shorter torus keeps the
orbitals with period ly, P'(i, j) = sum over images of P(i, j + n ly). Pair factors by distance, local tables unchanged."""
import sys, numpy as np, cbf
def fold(st, ly):
    g = st.geo; m = g.ly // ly; assert m * ly == g.ly and ly % (2 * g.lam) == 0; G = cbf.Geo(g.lx, ly, g.lam, 0, g.rb); l, o = G.lat, g.lat; M = G.L; P = st.Phi @ np.linalg.pinv(st.Phi); h = np.zeros((2 * M, 2 * M)); big = lambda n: l.x * g.ly + l.y + n * ly
    for n0 in range(m):
        for n in range(m): h += np.block([[P[np.ix_(big(n0) + s * g.L, big((n0 + n) % m) + t * g.L)] for t in (0, 1)] for s in (0, 1)]) / m
    e, v = np.linalg.eigh(-(h + h.T) / 2); N = int(round(st.N / m)); print("electrons", -e.sum().round(6), "occupations around the cut", -e[N - 2:N + 2].round(4)); k = {}
    r = np.minimum(np.abs(l.y[:, None] - l.y[None]), ly - np.abs(l.y[:, None] - l.y[None])); d = (l.x[None] - l.x[:, None]) % g.lx
    for q in "wuv": k[q] = getattr(st, q)[0][d * g.ly + r]   # depends on the displacement only (checked)
    i = np.random.default_rng(0).integers(g.L, size=(2, 500)); dx, dy = (o.x[i[1]] - o.x[i[0]]) % g.lx, (o.y[i[1]] - o.y[i[0]]) % g.ly; print("pair factors by displacement", max(np.abs(getattr(st, q)[i[0], i[1]] - getattr(st, q)[0][dx * g.ly + dy]).max() for q in "wuv"))
    prof = st.prof[l.x * g.ly + l.y]; return cbf.State(G, N, v[:, :N], st.b, U=st.U, t2=st.t2, prof=prof, **k, **{q: getattr(st, q) for q in ("f0", "fm", "hop", "kap", "ja")})
if __name__ == "__main__": st, _ = cbf.load(sys.argv[1]); fold(st, int(sys.argv[3])).save(sys.argv[2], it=0)
