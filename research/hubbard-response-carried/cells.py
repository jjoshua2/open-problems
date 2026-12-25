"""One set of numbers for every cell: tables, pair factors and orbital generators live on a reference lattice and are mapped to any torus
whose length holds a whole spin period. Only the starting mean-field orbitals are computed per cell, from the same few constants."""
import os, numpy as np, hubbf as H, pbf, mf
LAM, RH, RB, ORBR, PBAR, JX, JY = 8, 1, 3, 6, 0.2, 5, 17      # PBAR: reference density of doubled-or-empty sites in the pair factor of that kind; JX, JY: pair distances 0..4, 0..16
MF0 = [0, 0, 0, -0.05, 0, -0.5, 0, 0, 0, 0]; TAU, U0 = 0.4, 1.3
KW = dict(gate=True, tieB="uniform", tieH="stripe", tieT="stripe", tieJ="uniform")
FILL = {(8, 48, 176): ((0, 348), (372, 376))}      # open shell at the Fermi level: fill the next closed four-fold level at kx = +-pi/4 instead
TAB = ("B", "h0", "h", "e0", "e", "t0", "t")
_h = os.path.dirname(os.path.abspath(__file__)); 

class Ref:
    def __init__(s, lam=LAM):
        s.lam, s.ry = lam, 4 * lam; RY = s.ry; s.g = g = pbf.Geo(16, RY, lam, RH, RB, 1); _cache = os.path.join(_h, f"ref_classes_{lam}.npz")
        if not os.path.exists(_cache): c = g.classes(orbr=ORBR, **KW); np.savez(_cache + ".tmp.npz", **{q: c[q][0] for q in TAB + ("O",)}); os.replace(_cache + ".tmp.npz", _cache)
        s.lab = dict(np.load(_cache)); s.n = {q: int(s.lab[q].max()) + 1 for q in s.lab}; s.n["J"] = 3 * JX * JY; s.off = {}; n = 0
        for q in TAB + ("O", "J"): s.off[q] = n; n += s.n[q]
        s.P = n; X = pbf.expA(pbf.hop(H.Lattice(16, 16)), TAU / 2)[0]; l = H.Lattice(16, 16); th = np.zeros(n)      # start: a plain hopping kernel, a field on opposite spins
        d = pbf.disp(16, RY, RB); b = s.lab["B"]
        for k, (a, c) in enumerate(d): th[s.off["B"] + b[:, :, k].ravel()] = X[(a % 16) * 16 + (c - RY if 2 * c > RY else c) % 16]
        h0 = s.lab["h0"]; th[s.off["h0"] + h0[0][:, [2, 3]].ravel()] = -U0; th[s.off["h0"] + h0[1][:, [1, 3]].ravel()] = -U0; th[s.off["O"]:s.off["O"] + s.n["O"]] = 0; s.th0 = th
    def sl(s, q): return slice(s.off[q], s.off[q] + s.n[q])

class Cell:
    """maps of the shared numbers to one torus: label and weight (2 where a displacement meets itself around the torus)"""
    def __init__(s, ref, lx, ly, nup, mfp=MF0):
        LAM, RY = ref.lam, ref.ry; assert ly % (2 * LAM) == 0 and lx >= 6, "the length must hold a whole spin period"
        s.ref, s.nup = ref, nup; g = s.g = pbf.Geo(lx, ly, LAM, RH, RB, 1); l = g.lat; L = s.L = g.L; R = ref.g; ri = (l.x % 16) * RY + l.y % RY
        def slots(r, skip):
            a, b = pbf.disp(lx, ly, r)[skip:], pbf.disp(16, RY, r)[skip:]; f = lambda v, n: (v + n // 2) % n - n // 2; m = [b.index((f(p, lx) % 16, f(q, ly) % RY)) for p, q in a]
            w = np.array([(2.0 if 2 * abs(f(p, lx)) == lx else 1.0) * (2.0 if 2 * abs(f(q, ly)) == ly else 1.0) for p, q in a]); return np.array(m), w
        mB, wB = slots(RB, 0); mH, wH = slots(RH, 1); assert (wH == 1).all(); lb = ref.lab; s.lab = {}; s.wB = wB
        for q in TAB:
            z = np.take(lb[q], ri, axis=0 if q in ("t0", "t") else 1)
            if q == "B": z = z[:, :, mB]
            elif q in ("h", "e"): z = z[:, :, mH]
            elif q == "t": z = z[:, mH]
            s.lab[q] = z
        f = lambda v, n: (v + n // 2) % n - n // 2; dx, dy = f(l.x[None] - l.x[:, None], lx), f(l.y[None] - l.y[:, None], ly); near = np.abs(dx) + np.abs(dy) <= ORBR
        rj = ((ri // RY)[:, None] + dx) % 16 * RY + ((ri % RY)[:, None] + dy) % RY; O = np.full((2, L, 2, L), -1)
        for a in range(2):
            for b in range(2): O[a, :, b] = np.where(near, lb["O"][a, ri[:, None], b, rj], -1)
        s.lab["O"] = O; s.wO = np.where(2 * np.abs(dx) == lx, 2.0, 1.0); so = np.ones((2, L, 2, L)); so[0, :, 1] = so[1, :, 0] = g.stag[:, None]; s.sO = so * s.wO[None, :, None]; s.stag = g.stag
        jd = np.minimum(np.abs(dx), JX - 1) * JY + np.minimum(np.abs(dy), JY - 1); s.lab["J"] = np.stack([jd + k * JX * JY for k in range(3)]); s.jseen = np.unique(s.lab["J"])
        A = mf.hmf(l, mfp, LAM, -0.5); X = pbf.expA(pbf.hop(l), TAU / 2); hu, hd = A[:L, :L], -A[L:, L:]; hm = np.diag(np.diag(hu - hd) / 2); e, v = np.linalg.eigh(np.block([[(hu + hd) / 2, hm], [hm, (hu + hd) / 2]])); occ = np.r_[0:2 * nup] if (lx, ly, nup) not in FILL else np.r_[tuple(slice(*z) for z in FILL[lx, ly, nup])]; assert len(occ) == 2 * nup; emp = np.setdiff1d(np.arange(2 * L), occ); s.gap = min(abs(e[occ][:, None] - e[emp][None]).min(1).min(), 9); s.Phi0 = np.linalg.qr(np.kron(np.eye(2), X) @ v[:, occ])[0]
        # class maps for the derivative engine: one offset per block, weights in the scale
        c = dict(n=ref.P, sO=(np.sign(s.sO)).astype(np.float32), sE=np.stack([s.stag, s.stag]).astype(np.float32), cn=np.full(375, -1, np.int32))
        for q in TAB + ("O", "J"): c[q] = np.ascontiguousarray(np.where(s.lab[q] >= 0, s.lab[q] + ref.off[q], -1).astype(np.int32))
        s.cls = c; w = np.ones(ref.P); w[c["B"].ravel()] = np.broadcast_to(wB[None, None, :, None, None], c["B"].shape).ravel(); o = c["O"]; ww = np.broadcast_to(s.wO[None, :, None], o.shape); w[o[o >= 0]] = ww[o >= 0]; s.w = w
        s.nj = np.bincount(jd[0], minlength=JX * JY)              # sites at each distance from one site
        s.t0P = c["t0"]
    def rotate(s, Phi, o): O = np.append(o, 0.0)[s.lab["O"]] * s.sO; return np.linalg.qr(Phi + O.reshape(2 * s.L, -1) @ Phi)[0]
    def state(s, th, Phi, U=8.0):
        r = s.ref; t = {q: th[r.sl(q)][s.lab[q]] for q in TAB}; t["B"] = t["B"] * s.wB[None, None, :, None, None]; t["e0"] = t["e0"] * s.stag[None, :, None]; t["e"] = t["e"] * s.stag[None, :, None, None, None]
        J = th[r.sl("J")][s.lab["J"]]; t["t0"] = t["t0"].copy(); t["t0"][:, [0, 3]] -= PBAR * J[2, 0].sum()      # pair factor of (P - PBAR)(P' - PBAR), so its tail does not grow with the cell
        return pbf.PState(s.g, s.nup, s.nup, [Phi], U, w=J[0], u=J[1], v=J[2], **t)
    def deriv(s, st, conf, scale):
        """d log psi / d theta, times scale, centred pair factor included"""
        _, _, _, O, bad = st.evaluate(conf, s.cls, (scale * s.w).copy(), eloc=False); nP = ((conf == 0) | (conf == 3)).sum(1).astype(np.float32); j = s.ref.off["J"] + 2 * JX * JY; O[:, j:j + JX * JY] -= nP[:, None] * (PBAR * s.nj * scale[j:j + JX * JY]).astype(np.float32); return O, bad

def fill(th, ref, cells):          # pair distances no training cell has take the value of the nearest one that some cell has
    t = th[ref.sl("J")].reshape(3, JX, JY).copy(); seen = np.zeros(3 * JX * JY, bool); [seen.__setitem__(c.jseen, True) for c in cells]; seen = seen.reshape(3, JX, JY)
    a, b = np.where(seen[0]); out = t.copy()
    for x in range(JX):
        for y in range(JY):
            if not seen[0, x, y]: xc, yc = min(x, a.max()), y; yc = min(y, b[a == xc].max()); out[:, x, y] = t[:, xc, yc]
    r = th.copy(); r[ref.sl("J")] = out.ravel(); return r

def tail(ref, ck, avg=0.25):
    """averaged numbers of a run and the list of shared orbital steps that leads to them (the last share `avg` of the steps enters with falling weight)"""
    d = np.load(ck); hist, ths = d["hist"], d["ths"]; n = len(hist); m = max(1, int(round(avg * len(ths)))) if len(ths) else 1; ths = ths if len(ths) else d["th"][None]; src = [Cell(ref, *map(int, z.split(",")[:3])) for z in str(d["cells"]).split(";")]; h = list(hist[:n - m + 1])
    if m > 1: h.append(((1 - np.arange(1, m) / m)[:, None] * hist[n - m + 1:]).sum(0))
    return fill(ths[-m:].mean(0), ref, src), h

def build(cell, ck, avg=0.25):
    """state on any cell from a run: the shared orbital steps replayed on that cell's own mean-field orbitals"""
    th, h = tail(cell.ref, ck, avg); Phi = cell.Phi0
    for o in h: Phi = cell.rotate(Phi, o)
    return cell.state(th, Phi)

def coefs(ck, avg=0.25): d = np.load(ck); m = max(1, int(round(avg * len(d["cs"])))); return d["cs"][-m:].mean(0), float(d["c0s"][-m:].mean())
