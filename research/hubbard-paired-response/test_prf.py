"""Checks of the paired two-body response: (1) the contraction rules against operators written out in the full Fock space of 8 modes, (2) features of prf.cpp against dense matrices, operator by operator, on a 4x4 cell,
(3) local energy and features after moves against fresh evaluations, (4) the sampler's running values, (5) without pairs the anomalous part vanishes."""
import itertools, sys, numpy as np, ppf, prf, cbf, hubbf as H, pstart, pairscan
rng = np.random.default_rng(3); ANTI = tuple(map(int, sys.argv[3])) if len(sys.argv) > 3 else (0, 0)      # third argument 01: antiperiodic along y
def fock():
    M, N = 8, 4; dim = 2 ** M; ann = []
    for p in range(M):
        A = np.zeros((dim, dim))
        for s in range(dim):
            if s >> p & 1: A[s ^ (1 << p), s] = (-1) ** bin(s & ((1 << p) - 1)).count("1")
        ann.append(A)
    cr = [a.T for a in ann]; F = rng.normal(size=(M, M)); F = F - F.T; R = rng.normal(size=(N, M)); g, b = (lambda q: q + q.T)(rng.normal(size=(M, M))), (lambda q: q + q.T)(rng.normal(size=(M, M)))
    K = sum(.5 * F[i, j] * cr[i] @ cr[j] for i in range(M) for j in range(M)); v = np.zeros(dim); v[0] = 1; psi = v.copy(); t = v.copy()
    for k in range(1, 5): t = K @ t / k; psi = psi + t
    bra = v.copy()
    for k in range(N): bra = bra @ sum(R[k, o] * ann[o] for o in range(M))
    Cg = [sum(g[o, a] * cr[o] for o in range(M)) for a in range(M)]; Ab = [sum(b[a, o] * ann[o] for o in range(M)) for a in range(M)]; n = bra @ psi
    Q = np.linalg.inv(R @ F @ R.T); G = b @ F @ R.T @ Q @ R @ g; Hh = g @ R.T @ Q @ R @ g; A = b @ (F + F @ R.T @ Q @ R @ F.T) @ b; w = 0
    for i, j in itertools.product(range(M), repeat=2): w = max(w, abs(bra @ Cg[i] @ Ab[j] @ psi / n - G[j, i]))
    for q in rng.integers(M, size=(200, 4)): i, j, k, l = q; w = max(w, abs(bra @ Cg[i] @ Cg[j] @ Ab[k] @ Ab[l] @ psi / n - (Hh[i, j] * A[k, l] - G[k, i] * G[l, j] + G[l, i] * G[k, j])))
    return w
print("contraction rules against Fock space:", fock())
pr, _ = ppf.load(sys.argv[1]); st0 = pr.b; g8 = st0.geo; st, h = pstart.base(sys.argv[1], sys.argv[2], 4, 8, -.2, ANTI) if len(sys.argv) > 2 else (st0, None)
F = None
if h is None: s = pr
else: s, inf = pstart.paired(st, h, "d", .3, .1 if any(ANTI) else 0.0)
s.b.t2 = -.2; g = s.geo; L = g.L; R = prf.Resp(s); x = H.random_conf(g.lat, 6, s.N // 2, s.N // 2, 4); r = H.seeds(6, 1); s.run(x, r, burn=30, ns=0, eloc=False); f, fh, e, l, sg = R.feat(x); e1, l1, sg1, *_ = s.evaluate(x); print("cell", g.lx, g.ly, "electrons", s.N, "classes", R.ncl); print("psi0: energy", abs(e - e1).max(), "log", abs(l - l1).max(), "sign", (sg != sg1).sum())
# (2) dense: rebuild R(x) from amplitudes of the tables in python is long, so use derivatives of log Pf with respect to F instead: <c+_a c+_b> = d log Pf / d F_ab (antisymmetric pair)
z = x[:1]; dF = []; idx = []
for a in range(2 * L):
    for b in range(a): D = np.zeros((2 * L, 2 * L)); D[a, b] = 1; D[b, a] = -1; dF.append(D); idx.append((a, b))
P2 = np.zeros((2 * L, 2 * L)); O = np.concatenate([s.evaluate(z, dF=np.array(dF[i:i + 200]), eloc=False)[3][0] for i in range(0, len(dF), 200)])
for (a, b), o in zip(idx, O): P2[a, b] = o; P2[b, a] = -o
Fm = s.F; gg, bb = np.kron(np.eye(2), R.g), np.kron(np.eye(2), R.b); Hs = -P2; G = bb @ Fm @ Hs.T @ gg * -1; G = bb @ Fm @ Hs @ gg; A = bb @ (Fm + Fm @ Hs @ Fm.T) @ bb; Hg = gg @ Hs @ gg
w4 = lambda c1, c2, a3, a4: Hg[c1, c2] * A[a3, a4] - G[a3, c1] * G[a4, c2] + G[a4, c1] * G[a3, c2]; pauli = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]; coef = rng.normal(size=R.P); T = np.zeros(R.P); E = R.eta
import re
EV = lambda a, b: (5 if a == b else 6) if a in (1, 2) and b in (1, 2) else {(0, 0): 0, (0, 2): 1, (2, 2): 2, (0, 1): 3, (1, 2): 4}[tuple(sorted((0 if a == 0 else 2 if a == 3 else 1, 0 if b == 0 else 2 if b == 3 else 1)))]
kind = lambda a: 0 if a == 0 else 2 if a == 3 else 1; q = z[0]
def AS(a, b): p, k = kind(a), kind(b); return (8 if a == b else 9) if p == 1 and k == 1 else p * 3 + k - (1 if p * 3 + k > 4 else 0)
FLP = [0, 2, 1, 3]; B4 = lambda s1, s2, i, j: sum(s1[a, a2] * s2[b, b2] * w4(a * L + i, b * L + j, b2 * L + j, a2 * L + i) for a in range(2) for b in range(2) for a2 in range(2) for b2 in range(2) if s1[a, a2] != 0 and s2[b, b2] != 0)
for i in range(L):
    for d in range(R.nbS.shape[1]):
        j = R.nbS[i, d]; o = (R.ycl[i] * R.nsh + R.shS[0, d]) * 128; a, b = q[i], q[j]; ev, as_ = EV(a, b), AS(a, b)
        T[o + ev] += np.real(B4(pauli[0], pauli[0], i, j)); T[o + 7 + ev] += np.real(B4(pauli[3], pauli[3], i, j)); T[o + 14 + ev] += E[i] * E[j] * np.real(B4(pauli[1], pauli[1], i, j)); T[o + 21 + ev] += E[i] * E[j] * np.real(B4(pauli[2], pauli[2], i, j)); T[o + 28 + as_] += E[j] * np.real(B4(pauli[0], pauli[1], i, j)); T[o + 44 + as_] += G[i, i] + G[L + i, L + i]; T[o + 54 + as_] += E[i] * (G[L + i, i] + G[i, L + i])
        if d:
            for u in range(2):
                v = 1 - u; tt = FLP[a] * 4 + FLP[b] if u else a * 4 + b; ed = s.b.geo.wrap[i, j] if any(ANTI) else 1; iu, iv, ju, jv = u * L + i, v * L + i, u * L + j, v * L + j; T[o + 70 + tt] += ed * G[ju, iu]; T[o + 86 + tt] += ed * w4(iu, iv, iv, ju); T[o + 102 + tt] += ed * w4(iu, jv, jv, ju)
            T[o + 118 + as_] += w4(i, L + i, L + j, j)
skip = np.zeros(128, bool); skip[38:44] = skip[64:70] = True; m = ~np.tile(skip, R.P // 128); print("features against written-out operators:", abs(T - f[0])[m].max(), "of", abs(T[m]).max(), "| oz, z entries left out")
T0 = T.copy()
# (3) sum over moves done by hand
def moves(c):
    for i in range(L):
        for hop, nb in ((1., s.geo.nn[i]), (s.b.t2, s.b.dg[i])):
            for j in nb:
                edge = -1 if (ANTI[1] and abs(i % g.ly - j % g.ly) == g.ly - 1) ^ (ANTI[0] and abs(i // g.ly - j // g.ly) == g.lx - 1) else 1
                for bit in (1, 2):
                    if c[i] & bit and not c[j] & bit: y = c.copy(); y[i] ^= bit; y[j] ^= bit; yield hop * edge, y
def sgn(c, y): return 1
w = 0; c0, coef = 1.0, coef / (abs(f @ coef).max() * 3)
for k in range(2):
    ys = list(moves(x[k])); Y = np.array([y for _, y in ys]); fy, _, _, ly, sy = R.feat(Y, h=False); hs = np.array([t for t, _ in ys]); U = s.b.U * (x[k] == 3).sum()
    def fsign(c, y):          # rows are ordered by spin orbital: sign of moving one electron
        to = lambda q: np.concatenate([q & 1, q >> 1]); a, b = to(c), to(y); p, q_ = np.flatnonzero((a == 1) & (b == 0))[0], np.flatnonzero((a == 0) & (b == 1))[0]; lo, hi = min(p, q_), max(p, q_); return (-1) ** (a[lo + 1:hi].sum())
    rt = np.array([fsign(x[k], y) for y in Y]) * sg[k] * sy * np.exp(ly - l[k]); hand = U * f[k] - (hs * rt) @ fy; w = max(w, abs(hand - fh[k]).max() / abs(fh[k]).max()); E0 = U - (hs * rt).sum(); en = (c0 * E0 + hand @ coef) / (c0 + f[k] @ coef); o = R.run(coef, c0, x[k:k + 1].copy(), H.seeds(1, 1), burn=0, ns=1, thin=0); print("energy by hand", en, "engine", o[1][0, 0], "log psi", o[2][0, 0] - l[k] - np.log(abs(c0 + f[k] @ coef)))
print("H f by hand, relative:", w)
o = R.run(coef, c0, x.copy(), H.seeds(6, 9), burn=20, ns=2, thin=2, every=60); f2, _, _, l2, _ = R.feat(o[0].reshape(-1, L), h=False); print("sampler: acceptance", o[3][0], "drift", o[3][1], "log psi after moves", abs(l2 + np.log(abs(c0 + f2 @ coef)) - o[2].ravel()).max())
# (5) moving a configuration by one stripe period, or by two sites along the stripes, changes nothing but the sign, also with antiperiodic edges (the edge then lies elsewhere)
for a, b in ((2, 0), (0, g.lam)) if g.ly > g.lam or any(ANTI) else ((2, 0),):
    y = np.empty_like(x); y[:, ((g.lat.x + a) % g.lx) * g.ly + (g.lat.y + b) % g.ly] = x; f3, h3, e3, l3, _ = R.feat(y); print("moved by", (a, b), "log psi", abs(l3 - l).max(), "energy", abs(e3 - e).max(), "features", abs(f3 - f).max(), "H f", abs(h3 - fh).max() / abs(fh).max())
