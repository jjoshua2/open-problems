"""Carry the local terms of a trained propagator state to another torus or stripe period: transfer.py in.npz out.npz lx ly nup lam [ref or mean-field list]"""
import sys, numpy as np, pbf, start, mf
src, out, lx, ly, nup, lam = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]); mfp = eval(sys.argv[7]) if len(sys.argv) > 7 else 126; mfp = start.FIT[mfp] if isinstance(mfp, int) else mfp
s, d = pbf.load(src); g0 = s.geo; g = pbf.Geo(lx, ly, lam, g0.rh, g0.rb); l, o = g.lat, g0.lat; y = l.y % (2 * lam); wall = y // lam
def pick(a, site_axis):          # same position inside the stripe domain, same sublattice; other periods: position scaled inside the domain
    yy = l.y % lam
    if lam == g0.lam: ys = yy + g0.lam * wall; flip = 0 * yy
    else:
        half = np.minimum(yy, lam - 1 - yy); hs = np.minimum(half, g0.lam // 2 - 1) if lam > g0.lam else half * (g0.lam // 2) // (lam // 2); ys = np.where(yy == half, hs, g0.lam - 1 - hs) + g0.lam * wall
    px = (l.x + ((l.y + l.x) - (ys + l.x))) % 2; return np.take(a, o_site(px, ys), axis=site_axis)          # keep the parity x + y
def o_site(x, y): return (x % g0.lx) * g0.ly + y % g0.ly
k = {q: pick(getattr(s, q), 1 if q in ("B", "h0", "h") else 0) for q in ("B", "h0", "h", "t0", "t")}; 
def slots(r, skip):              # new slot -> old slot of the same displacement, weight 1 / number of new slots that share it
    a, b = pbf.disp(lx, ly, r)[skip:], pbf.disp(g0.lx, g0.ly, r)[skip:]; sg = lambda v, n: v if 2 * v <= n else v - n; m = [b.index((sg(p, lx) % g0.lx, sg(q, ly) % g0.ly)) for p, q in a]; m = np.array(m); return m, 1.0 / np.bincount(m)[m]
mB, cB = slots(g0.rb, 0); mH, cH = slots(g0.rh, 1); k["B"] = k["B"][:, :, mB] * cB[:, None, None]; k["h"] = k["h"][:, :, mH] * cH[:, None, None]; k["t"] = k["t"][:, mH] * cH[:, None, None]
k = {q: v.copy() for q, v in k.items()}
for q in "wuv": k[q] = start.pair_by_distance(l, getattr(s, q), o)
p0, gaps = pbf.start(lx, ly, nup, lam, mfp, 0.4, 0.0, rh=g0.rh, rb=g0.rb); Phi = p0.Phi
if lam == g0.lam and lx == g0.lx and ly > g0.ly:      # same stripes, longer cell: extend the trained orbital projector by distance and purify it
    Phi = []; dy = (l.y[None] - l.y[:, None] + ly // 2) % ly - ly // 2; ok = np.abs(dy) < g0.ly // 2; i0 = o_site(l.x, l.y); j0 = (l.x[None] % g0.lx) * g0.ly + (l.y[:, None] + dy) % g0.ly
    for p in s.Phi: q = np.linalg.qr(p)[0]; P0 = q @ q.T; Pn = np.where(ok, P0[i0[:, None], j0], 0.0); e_, v_ = np.linalg.eigh((Pn + Pn.T) / 2); print("occupations around the cut", e_[-nup - 2:-nup + 2].round(3)); Phi.append(v_[:, -nup:])
st = pbf.PState(g, nup, nup, Phi, s.U, **k)
c = np.random.default_rng(0); import hubbf as H; x = H.random_conf(l, 4, nup, nup, 1); base = st.evaluate(x, eloc=False)[1]; w = []
for m, f in g.gen: z = np.empty_like(x); z[:, m] = x; z = np.array([0, 2, 1, 3], np.int8)[z] if f else z; w.append(abs(st.evaluate(z, eloc=False)[1] - base).max())
print("gaps", gaps, "symmetry check", np.array(w).round(9)); st.save(out)
