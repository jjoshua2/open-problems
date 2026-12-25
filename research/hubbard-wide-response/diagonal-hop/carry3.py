"""Carry a trained response state (spin order in the plane) to another cell and stripe spacing: carry3.py in.npz out.npz lx ly lam walls nup "[seven mean-field numbers]" "[those of the source]".
Rows are matched by their distance from the nearest stripe, linear between rows. Orbitals = (1 + O) mean field, with O short ranged, fitted on the source and moved in the same way.
The response coefficients (if any) move with the rows and keep their scale."""
import sys, numpy as np, pbf, start
src, out = sys.argv[1:3]; lx, ly, lam, walls, nup = map(int, sys.argv[3:8]); p1, p0 = eval(sys.argv[8]), eval(sys.argv[9]); s, d = pbf.load(src); g0 = s.geo; assert g0.mix and g0.walls == 1
g = pbf.Geo(lx, ly, lam, g0.rh, g0.rb, 1, walls); l, o = g.lat, g0.lat; L, L0 = g.L, g0.L; gap = lam / walls; n0 = g0.lam // 2
r = (l.y + .5) % gap; up = r < gap / 2; dist = np.where(up, r, gap - r)          # distance from the stripe on the nearer side; up: the stripe is below
c = np.clip(dist * min(1, g0.lam / gap) - .5, 0, n0 - 1); k0 = np.minimum(c.astype(int), n0 - 2); w1 = c - k0; SRC = []
for k in (k0, k0 + 1): ys = np.where(up, k, g0.lam - 1 - k); px = (l.x + l.y + ys) % 2; SRC.append((px * g0.ly + ys, px, ys))
W = [1 - w1, w1]; SG = [g.stag * g0.stag[i] for i, _, _ in SRC]
def pick(a, ax, sign=False):
    sh = [1] * a.ndim; sh[ax] = L; return sum(np.take(a, i, axis=ax) * (w * (q if sign else 1)).reshape(sh) for (i, _, _), w, q in zip(SRC, W, SG))
sg = lambda v, n: (v + n // 2) % n - n // 2
def slots(r_, skip):
    a, b = pbf.disp(lx, ly, r_)[skip:], pbf.disp(g0.lx, g0.ly, r_)[skip:]; m = np.array([b.index((sg(p, lx) % g0.lx, sg(q, ly) % g0.ly)) for p, q in a]); return m, 1.0 / np.bincount(m)[m]
mB, cB = slots(g0.rb, 0); mH, cH = slots(g0.rh, 1); K = {q: pick(getattr(s, q), 1, q[0] == "e") for q in ("B", "h0", "h", "e0", "e")}; K.update({q: pick(getattr(s, q), 0) for q in ("t0", "t")})
K["B"] = K["B"][:, :, mB] * cB[:, None, None]; K["h"] = K["h"][:, :, mH] * cH[:, None, None]; K["e"] = K["e"][:, :, mH] * cH[:, None, None]; K["t"] = K["t"][:, mH] * cH[:, None, None]
for q in "wuv": K[q] = start.pair_by_distance(l, getattr(s, q), o)
def mean(ge, nup, p):
    import mf; la = ge.lat; n = ge.L; A = mf.hmf(la, [*p[:7], 0, 0, 0], ge.lam / ge.walls, -0.5); hu, hd = A[:n, :n], -A[n:, n:]; hm = np.diag(np.diag(hu - hd) / 2); e, v = np.linalg.eigh(np.block([[(hu + hd) / 2, hm], [hm, (hu + hd) / 2]])); print("gap", e[2 * nup] - e[2 * nup - 1]); return np.linalg.qr(np.kron(np.eye(2), pbf.expA(pbf.hop(la), .2)) @ v[:, :2 * nup])[0]
q0, q1 = mean(g0, s.N[0], p0), mean(g, nup, p1); P = s.Phi[0]; T = P @ np.linalg.inv(q0.T @ P) - q0          # (1 + O) q0 = q0 + T
R = 6; cl = g0.classes(orbr=R); lab, n = cl["O"]; lab = lab.reshape(2 * L0, -1); so = cl["sO"].reshape(2 * L0, -1); M = np.zeros((n, n)); rhs = np.zeros(n)
for i in range(2 * L0): D = np.zeros((n, q0.shape[1])); m = lab[i] >= 0; np.add.at(D, lab[i][m], so[i][m][:, None] * q0[m]); M += D @ D.T; rhs += D @ T[i]
o0 = np.append(np.linalg.solve(M + 1e-3 * np.trace(M) / n * np.eye(n), rhs), 0.0); O0 = (o0[lab] * so).reshape(2, L0, 2, L0); f = np.linalg.qr(q0 + O0.reshape(2 * L0, -1) @ q0)[0]
ld = lambda a, b: np.linalg.slogdet(a.T @ b)[1].round(4); print("log overlap with the trained orbitals: mean field", ld(q0, P), "with O", ld(f, P))
O1 = np.zeros((2, L, 2, L)); I = np.arange(L); dx, dy = sg(l.x[None] - l.x[:, None], lx), sg(l.y[None] - l.y[:, None], ly); near = np.abs(dx) + np.abs(dy) <= R
for (i, px, ys), w, q in zip(SRC, W, SG):
    j = ((px[:, None] + dx) % g0.lx) * g0.ly + (ys[:, None] + dy) % g0.ly; mult = 1.0
    if lx != g0.lx: t = (px[:, None] + dx) % g0.lx; mult = 1.0 / sum(((dx + k * g0.lx) >= -(lx // 2)) & ((dx + k * g0.lx) < lx - lx // 2) & (np.abs(dx + k * g0.lx) + np.abs(dy) <= R) for k in range(-2, 3)).clip(1)
    for a in range(2):
        for b in range(2): O1[a, :, b] += (w * (q if a != b else 1))[:, None] * near * mult * O0[a][i[:, None], b, j]
Phi = np.linalg.qr(q1 + O1.reshape(2 * L, -1) @ q1)[0]; st = pbf.PState(g, nup, nup, [Phi], s.U, **K); ex = {}
import hubbf as H; x = H.random_conf(l, 4, nup, nup, 1); base = st.evaluate(x, eloc=False)[1]; w = []
for m, fl in g.gen: z = np.empty_like(x); z[:, m] = x; z = np.array([0, 2, 1, 3], np.int8)[z] if fl else z; w.append(abs(st.evaluate(z, eloc=False)[1] - base).max())
print("symmetry check", np.array(w).round(7))
if "coef" in d:
    C = d["coef"].reshape(n0, -1); f0 = lam // 2; row = [np.flatnonzero(l.y == y)[0] for y in range(f0)]; ex = dict(coef=np.concatenate([(1 - w1[i]) * C[k0[i]] + w1[i] * C[k0[i] + 1] for i in row]), c0=d["c0"], taus=[.4], rmax=1); print("classes", n0, "->", f0)
st.save(out, **ex)
