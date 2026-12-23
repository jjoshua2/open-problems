"""Carry the local terms of a trained propagator state to another torus or stripe period: transfer.py in.npz out.npz lx ly nup lam [ref or mean-field list]"""
import sys, numpy as np, pbf, start, mf
src, out, lx, ly, nup, lam = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]); mfp = eval(sys.argv[7]) if len(sys.argv) > 7 else 126; mfp = start.FIT[mfp] if isinstance(mfp, int) else mfp
s, d = pbf.load(src); g0 = s.geo; g = pbf.Geo(lx, ly, lam, g0.rh, g0.rb, g0.mix); l, o = g.lat, g0.lat; y = l.y % (2 * lam); wall = y // lam
def pick(a, site_axis):          # same position inside the stripe domain, same sublattice; other periods: position scaled inside the domain
    yy = l.y % lam
    if lam == g0.lam: ys = yy + g0.lam * wall; flip = 0 * yy
    else:
        half = np.minimum(yy, lam - 1 - yy); hs = np.minimum(half, g0.lam // 2 - 1) if lam > g0.lam else half * (g0.lam // 2) // (lam // 2); ys = np.where(yy == half, hs, g0.lam - 1 - hs) + g0.lam * wall
    px = (l.x + ((l.y + l.x) - (ys + l.x))) % 2; global src_site; src_site = o_site(px, ys); return np.take(a, src_site, axis=site_axis)          # keep the parity x + y
def o_site(x, y): return (x % g0.lx) * g0.ly + y % g0.ly
k = {q: pick(getattr(s, q), 1 if q in ("B", "h0", "h", "e0", "e") else 0) for q in ("B", "h0", "h", "t0", "t", "e0", "e")}
if g.mix: sg = g.stag * np.take(g0.stag, src_site); k["e0"] = k["e0"] * sg[None, :, None]; k["e"] = k["e"] * sg[None, :, None, None, None]; 
def slots(r, skip):              # new slot -> old slot of the same displacement, weight 1 / number of new slots that share it
    a, b = pbf.disp(lx, ly, r)[skip:], pbf.disp(g0.lx, g0.ly, r)[skip:]; sg = lambda v, n: v if 2 * v <= n else v - n; m = [b.index((sg(p, lx) % g0.lx, sg(q, ly) % g0.ly)) for p, q in a]; m = np.array(m); return m, 1.0 / np.bincount(m)[m]
mB, cB = slots(g0.rb, 0); mH, cH = slots(g0.rh, 1); k["B"] = k["B"][:, :, mB] * cB[:, None, None]; k["h"] = k["h"][:, :, mH] * cH[:, None, None]; k["e"] = k["e"][:, :, mH] * cH[:, None, None]; k["t"] = k["t"][:, mH] * cH[:, None, None]
k = {q: v.copy() for q, v in k.items()}
for q in "wuv": k[q] = start.pair_by_distance(l, getattr(s, q), o)
p0, gaps = pbf.start(lx, ly, nup, lam, mfp, 0.4, 0.0, rh=g0.rh, rb=g0.rb, mix=g0.mix); Phi = p0.Phi
if g.mix or (lam == g0.lam and (lx != g0.lx)):          # trained orbitals = (1 + O) mean-field orbitals, O short ranged and tied by symmetry: fit O on the old cell, apply it on the new one
    R = 6; q0, _ = pbf.start(g0.lx, g0.ly, s.N[0], g0.lam, start.FIT[126], 0.4, 0.0, rh=g0.rh, rb=g0.rb, mix=g0.mix); c0, c1 = g0.classes(orbr=R), g.classes(orbr=R)
    def key(ge, cl):              # class -> (spins, position in the stripe, displacement) of one member with the smallest description
        lab = cl["O"][0].reshape(2 if not ge.mix else 2, ge.L, -1, ge.L) if ge.mix else cl["O"][0][:, :, None, :]; o_ = {}; la = ge.lat
        for (a_, i_, b_, j_) in zip(*np.where(lab >= 0)):
            if la.y[i_] >= 2 * ge.lam or la.x[i_] >= 2: continue
            sgn = lambda v, n: (v + n // 2) % n - n // 2; dx, dy = sgn(la.x[j_] - la.x[i_], ge.lx), sgn(la.y[j_] - la.y[i_], ge.ly)
            o_.setdefault(int(lab[a_, i_, b_, j_]), set()).add((int(a_), int(la.x[i_]), int(la.y[i_] * g0.lam // ge.lam), int(b_), int(abs(dx)), int(dy)))
        return o_
    n0 = c0["O"][1]; Phi = []; A = []; Y = []
    for p, q in zip(s.Phi, q0.Phi):
        t = p @ np.linalg.inv(q.T @ p) - q; Y.append(t)
    lab = c0["O"][0]; so = c0["sO"]; M = np.zeros((n0, n0)); rhs = np.zeros(n0); lab = lab.reshape(2 * g0.L, -1)[None] if g0.mix else lab; so = so.reshape(2 * g0.L, -1)[None] if g0.mix else so
    for h in range(len(q0.Phi)):
        q, t = q0.Phi[h], Y[h]
        for i in range(q.shape[0]): D_ = np.zeros((n0, q.shape[1])); m_ = lab[h, i] >= 0; np.add.at(D_, lab[h, i][m_], so[h, i][m_][:, None] * q[m_]); M += D_ @ D_.T; rhs += D_ @ t[i]
    o0 = np.linalg.solve(M + 1e-3 * np.trace(M) / n0 * np.eye(n0), rhs); k0, k1 = key(g0, c0), key(g, c1); inv = {z: q for q, v in k0.items() for z in v}; o1 = np.zeros(c1["O"][1] + 1); miss = 0
    for q, v in k1.items():
        hit = [inv[z] for z in v if z in inv]; miss += not hit; o1[q] = np.mean([o0[z] for z in hit]) if hit else 0
    print("orbital generator: classes", n0, "->", c1["O"][1], "unmatched", miss); O1 = o1[c1["O"][0]] * c1["sO"]; O1 = [O1.reshape(2 * g.L, -1)] if g.mix else O1; Phi = [np.linalg.qr(p + o_ @ p)[0] for p, o_ in zip(p0.Phi, O1)]
    chk = [np.linalg.qr(p + o_ @ p)[0] for p, o_ in zip(q0.Phi, [(np.append(o0, 0)[c0["O"][0]] * c0["sO"]).reshape(2 * g0.L, -1)] if g0.mix else np.append(o0, 0)[c0["O"][0]])]; print("log overlap of the fit with the trained orbitals", [np.linalg.slogdet(a.T @ b)[1].round(4) for a, b in zip(chk, s.Phi)], "of the mean field", [np.linalg.slogdet(a.T @ b)[1].round(4) for a, b in zip(q0.Phi, s.Phi)])
elif lam == g0.lam and lx == g0.lx and ly > g0.ly:      # same stripes, longer cell: extend the trained orbital projector by distance and purify it
    Phi = []; dy = (l.y[None] - l.y[:, None] + ly // 2) % ly - ly // 2; ok = np.abs(dy) < g0.ly // 2; i0 = o_site(l.x, l.y); j0 = (l.x[None] % g0.lx) * g0.ly + (l.y[:, None] + dy) % g0.ly
    for p in s.Phi: q = np.linalg.qr(p)[0]; P0 = q @ q.T; Pn = np.where(ok, P0[i0[:, None], j0], 0.0); e_, v_ = np.linalg.eigh((Pn + Pn.T) / 2); print("occupations around the cut", e_[-nup - 2:-nup + 2].round(3)); Phi.append(v_[:, -nup:])
st = pbf.PState(g, nup, nup, Phi, s.U, **k)
c = np.random.default_rng(0); import hubbf as H; x = H.random_conf(l, 4, nup, nup, 1); base = st.evaluate(x, eloc=False)[1]; w = []
for m, f in g.gen: z = np.empty_like(x); z[:, m] = x; z = np.array([0, 2, 1, 3], np.int8)[z] if f else z; w.append(abs(st.evaluate(z, eloc=False)[1] - base).max())
print("gaps", gaps, "symmetry check", np.array(w).round(9)); st.save(out)
