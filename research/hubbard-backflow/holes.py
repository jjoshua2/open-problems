"""How a neighbouring pair of spins responds to holes around it, and how holes sit relative to each other: holes.py state.npz chains samples thin burn seed"""
import sys, numpy as np, cbf, obs
np.set_printoptions(precision=4, suppress=True, linewidth=150)
st, d = cbf.load(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); g = st.geo; L, l, nn, lx, ly, lam = g.L, g.lat, g.nn, g.lx, g.ly, g.lam; oc, _, _, _ = obs.sample(st, nc, ns, thin, burn, seed, d.get("x"), eloc=False); x = np.ascontiguousarray(oc.transpose(1, 0, 2).reshape(-1, L)); B = 16
I = np.arange(L); pr = np.concatenate([np.stack([I, nn[:, 0]], 1), np.stack([I, nn[:, 2]], 1)]); f = obs.flip(st, x, pr); one = (x == 1) | (x == 2); h = x == 0; sz = ((x == 1) * 1. - (x == 2)) / 2; both = one[:, pr[:, 0]] & one[:, pr[:, 1]];       # S.S = (Sx Sx + Sy Sy) from exchange + Sz Sz
C = f + sz[:, pr[:, 0]] * sz[:, pr[:, 1]]; around = np.array([[q for q in np.r_[nn[a], nn[b]] if q not in (a, b)] for a, b in pr]); k = h[:, around].sum(2); r = np.minimum(l.y % lam, lam - 1 - l.y % lam); row = r[pr].mean(1)
def blk(v, m): v, m = v.reshape(B, -1), m.reshape(B, -1); q = (v * m).sum(1) / m.sum(1); return q.mean(), q.std(ddof=1) / np.sqrt(B)
print(sys.argv[1], "\nS.S on a bond of two spins by the number of holes among its six neighbours (all bonds | bonds in the middle of a domain | bonds at the wall)")
mid = np.broadcast_to(row >= lam / 2 - 1.5, both.shape); wall = np.broadcast_to(row <= 1, both.shape)
for q in range(5): print("  ", q, " | ".join("%.4f +- %.4f" % blk(C, both & (k == q) & w) for w in (np.ones_like(both), mid, wall)), " share %.3f" % ((k == q) & both)[both].mean())
S = sum(blk(C[:, w * L:(w + 1) * L], both[:, w * L:(w + 1) * L])[0] for w in (0, 1)) / 2; H_ = h.astype(float); n0 = np.array([H_[:, l.y == y].mean() for y in range(ly)])[l.y]
print("holes: <h_i h_j> / (<h_i><h_j>), (dx, dy)"); G = H_.reshape(-1, lx, ly); N0 = n0.reshape(lx, ly)
for dx, dy in ((0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (3, 0), (0, 3), (3, 1), (2, 2)):
    v = G * np.roll(G, (-dx, -dy), (1, 2)); m = (v.reshape(B, -1).mean(1)) / (N0 * np.roll(N0, (-dx, -dy), (0, 1))).mean(); print(f"   ({dx},{dy}) {m.mean():.3f} +- {m.std(ddof=1) / 4:.3f}", end="")
print()
