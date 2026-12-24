"""Propagator-backflow states (pbf.cpp): parameters tied by the symmetry of a stripe, starting points, sampling."""
import ctypes, os, numpy as np, hubbf as H, mf
_h = os.path.dirname(os.path.abspath(__file__)); lib = ctypes.CDLL(os.path.join(_h, "libpbf.so")); P = H.P; C = ctypes.c_int; D = ctypes.c_double; VP = ctypes.c_void_p

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C * 2), ("K", C), ("KB", C), ("mix", C), ("U", D), ("nn", VP), ("nb", VP), ("nbB", VP), ("Phi", VP * 2)] + [(k, VP) for k in ("B", "h0", "h", "w", "u", "v", "t0", "t", "e0", "e", "cn")]

def disp(lx, ly, rmax):                # distinct displacements with |dx| + |dy| <= rmax, nearest first
    o = {}
    for dx in range(-lx // 2, lx // 2 + 1):
        for dy in range(-ly // 2, ly // 2 + 1):
            k = (dx % lx, dy % ly); r = abs(dx) + abs(dy)
            if r <= rmax and (k not in o or r < o[k][0]): o[k] = (r, abs(dx), dx, dy)
    return [k for k, _ in sorted(o.items(), key=lambda t: t[1])]

class Geo:
    def __init__(s, lx, ly, lam, rh=2, rb=3, mix=0, walls=1):
        s.lx, s.ly, s.lam, s.rh, s.rb, s.mix, s.walls = lx, ly, lam, rh, rb, mix, walls; l = s.lat = H.Lattice(lx, ly); s.L = l.L; S = lambda a, b: (a % lx) * ly + b % ly; s.S = S
        s.nb = np.stack([S(l.x + a, l.y + b) for a, b in disp(lx, ly, rh)[1:]], 1).astype(np.int32).copy(); s.nbB = np.stack([S(l.x + a, l.y + b) for a, b in disp(lx, ly, rb)], 1).astype(np.int32).copy(); s.K, s.KB = s.nb.shape[1], s.nbB.shape[1]
        s.nn = l.nn; x, y = l.x, l.y
        s.gen = [(S(x + 1, y), 1), (S(x, y + lam), 1), (S(-x, y), 0), (S(x, -1 - y), 0)]            # site map, spin flip: symmetry of the bond-centred stripe
        s.stag = (-1.0) ** (x + y + y // lam)              # sign of the order parameter (up to its slow envelope)
        if walls > 1: s.stag = np.rint((-1.0) ** (x + y) * np.sign(np.round(np.sin(walls * np.pi / lam * (y + .5)), 9)))      # odd number of walls in lam rows: stripes lam / walls apart
        if mix: s.gen = [(m, 0) for m, _ in s.gen] + [(np.arange(s.L), 1)]                       # order in the spin x-y plane: translations keep up and down
        s.uni = [(S(x + 1, y), 0), (S(x, y + 1), 0), (np.arange(s.L), 1), (S(-x, y), 0), (S(x, -y), 0)]    # full symmetry of the torus
    def labels(s, n, maps):
        lab = np.arange(n)
        while True:
            new = lab.copy()
            for m in maps: t = new.copy(); np.minimum.at(new, m, t); new = np.minimum(new, new[m])
            if (new == lab).all(): break
            lab = new
        u, inv = np.unique(lab, return_inverse=True); return inv.reshape(-1), len(u)
    def classes(s, gate=False, tieB="stripe", tieH="uniform", tieT="uniform", tieJ="uniform", orbr=None):
        """class maps (int32, -1 = fixed), offsets and scales of every block of parameters"""
        L, K, KB = s.L, s.K, s.KB; G = dict(stripe=s.gen, uniform=s.uni); fl = np.array([[0, 1, 2, 3], [0, 2, 1, 3]]); out = {}
        inv = lambda nb: [np.array([{t: d for d, t in enumerate(r)}]) for r in nb]                     # noqa
        def slot(nb):                    # slot of target j in the list of i
            m = np.full((L, L), -1); m[np.arange(L)[:, None], nb] = np.arange(nb.shape[1]); return m
        sH, sB = slot(s.nb), slot(s.nbB); t2, i2 = np.meshgrid(np.arange(2), np.arange(L), indexing="ij")
        def reg(name, shape, maps): lab, n = s.labels(int(np.prod(shape)), maps); out[name] = (lab.reshape(shape).astype(np.int32), n)
        r = np.ravel_multi_index
        I = np.arange(L)
        m = [];
        sh = (2, L, KB, 2, 4)
        for g, f in G[tieB]: a = np.indices(sh); m.append(r((a[0] ^ f, g[a[1]], sB[g[a[1]], g[s.nbB[a[1], a[2]]]], a[3], fl[f][a[4]]), sh).ravel())
        if not gate: a = np.indices(sh); m.append(r((a[0], a[1], a[2], 0 * a[3], 0 * a[4]), sh).ravel())
        reg("B", sh, m)
        m = []
        for g, f in G[tieH]: a = np.indices((2, L, 4)); m.append(r((a[0] ^ f, g[a[1]], fl[f][a[2]]), (2, L, 4)).ravel())
        reg("h0", (2, L, 4), m); m = []
        for g, f in G[tieH]: a = np.indices((2, L, K, 4, 4)); m.append(r((a[0] ^ f, g[a[1]], sH[g[a[1]], g[s.nb[a[1], a[2]]]], fl[f][a[3]], fl[f][a[4]]), (2, L, K, 4, 4)).ravel())
        reg("h", (2, L, K, 4, 4), m)
        for q in ("h0", "h"): out[q.replace("h", "e")] = (out[q][0].copy(), out[q][1]) if s.mix else (np.full(out[q][0].shape, -1, np.int32), 0)
        out["sE"] = np.stack([s.stag, s.stag]).astype(np.float32); m = []
        for g, f in s.gen: a = np.indices((2, L, L)); m.append(r((a[0] ^ f, g[a[1]], g[a[2]]), (2, L, L)).ravel())
        so = np.ones((2, L, L), np.float32)
        if not s.mix: reg("O", (2, L, L), m)
        else:                            # spin-diagonal and spin-mixing generators; the latter carry the staggered sign of their row
            m = []
            for g, f in s.gen: a = np.indices((2, L, 2, L)); m.append(r((a[0] ^ f, g[a[1]], a[2] ^ f, g[a[3]]), (2, L, 2, L)).ravel())
            lab, n = s.labels(4 * L * L, m); out["O"] = (lab.reshape(2, L, 2, L).astype(np.int32), n); so = np.ones((2, L, 2, L), np.float32); so[0, :, 1] = so[1, :, 0] = s.stag[:, None]
        m = []
        if orbr is not None:             # keep generators up to a distance
            l = s.lat; dx = np.abs(l.x[:, None] - l.x[None]); dy = np.abs(l.y[:, None] - l.y[None]); dd = np.minimum(dx, s.lx - dx) + np.minimum(dy, s.ly - dy); lab, n = out["O"]; lab = np.where((dd[None, :, None] if s.mix else dd[None]) <= orbr, lab, -1); u, inv_ = np.unique(lab, return_inverse=True); lab = inv_.reshape(lab.shape) - 1; out["O"] = (lab.astype(np.int32), lab.max() + 1)
        out["sO"] = so
        for g, f in G[tieT]: a = np.indices((L, 4)); m.append(r((g[a[0]], fl[f][a[1]]), (L, 4)).ravel())
        reg("t0", (L, 4), m); m = []
        for g, f in G[tieT]: a = np.indices((L, K, 4, 4)); m.append(r((g[a[0]], sH[g[a[0]], g[s.nb[a[0], a[1]]]], fl[f][a[2]], fl[f][a[3]]), (L, K, 4, 4)).ravel())
        reg("t", (L, K, 4, 4), m); m = [r(np.indices((3, L, L))[[0, 2, 1]], (3, L, L)).ravel()]
        for g, f in G[tieJ]: a = np.indices((3, L, L)); m.append(r((a[0], g[a[1]], g[a[2]]), (3, L, L)).ravel())
        reg("J", (3, L, L), m); used = np.array([(s_ < 2 and p == 0 or s_ == 2) and d + h + p <= 4 for s_ in range(3) for d in range(5) for h in range(5) for p in range(5)]); out["cn"] = (np.where(used, np.cumsum(used) - 1, -1).astype(np.int32), int(used.sum())); return out

T2 = float(os.environ.get("T2", "0"))        # diagonal hopping of the Hamiltonian (local energies only)
def set_t2(lib, g):
    dg = np.ascontiguousarray(H.Lattice(g.lx, g.ly, 8).nb[:, 4:], np.int32); lib.set_t2(D(T2), H.P(dg), C(dg.size))
class PState:
    KEYS = ("B", "h0", "h", "w", "u", "v", "t0", "t", "e0", "e", "cn")
    def __init__(s, geo, nup, ndn, Phi, U=8.0, **k):
        s.geo, s.N, s.U = geo, (nup, ndn), U; L = geo.L; s.Phi = [np.ascontiguousarray(p, np.float64) for p in Phi]
        z = dict(B=np.zeros((2, L, geo.KB, 2, 4)), h0=np.zeros((2, L, 4)), h=np.zeros((2, L, geo.K, 4, 4)), w=np.zeros((L, L)), u=np.zeros((L, L)), v=np.zeros((L, L)), t0=np.zeros((L, 4)), t=np.zeros((L, geo.K, 4, 4)), e0=np.zeros((2, L, 4)), e=np.zeros((2, L, geo.K, 4, 4)), cn=np.zeros(375))
        if "B" in k and np.ndim(k["B"]) == 3: k["B"] = np.broadcast_to(k["B"][..., None, None], z["B"].shape)
        for q in s.KEYS: setattr(s, q, np.array(k.get(q, z[q]), np.float64, order="C")); assert getattr(s, q).shape == z[q].shape, q
        assert (s.Phi[0].shape == (2 * L, nup + ndn)) if geo.mix else (s.Phi[0].shape == (L, nup) and s.Phi[1].shape == (L, ndn))
    def pars(s):
        g = s.geo; set_t2(lib, g); p = Pars(); p.L = g.L; p.N[0], p.N[1] = s.N; p.K, p.KB, p.U, p.mix = g.K, g.KB, s.U, g.mix; ptr = lambda a: a.ctypes.data; p.nn, p.nb, p.nbB = ptr(g.nn), ptr(g.nb), ptr(g.nbB); p.Phi[0], p.Phi[1] = ptr(s.Phi[0]), ptr(s.Phi[-1])
        for q in s.KEYS: setattr(p, q, ptr(getattr(s, q)))
        return p
    def run(s, conf, rng, seeded=True, burn=0, ns=1, thin=1, pnn=0.35, pany=0.10, every=4, single=False, eloc=True):
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan) if eloc else None; ol = np.full((ns, nc), np.nan); info = np.zeros(3); p = s.pars()
        lib.prun(C(int(single)), ctypes.byref(p), C(nc), P(conf), P(rng), C(int(seeded)), C(burn), C(ns), C(thin), D(pnn), D(pany), C(every), P(oc), P(oe), P(ol), P(info)); return oc, oe, ol, info
    def evaluate(s, conf, cls=None, scale=None, eloc=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32); O = None; p = s.pars(); nP = 0; a = [None] * 12
        if cls is not None: nP = cls["n"]; O = np.empty((n, nP), np.float32); a = [cls[k] for k in ("B", "h0", "h", "O", "sO", "t0", "t", "e0", "e", "sE", "J", "cn")]
        bad = lib.peval(ctypes.byref(p), C(n), P(conf), P(e), P(l), P(sg), C(nP), *[P(q) for q in a], P(scale), P(O)); return e, l, sg, O, bad
    def updated(s, cls, d):
        """new state after the step d (one number per class, already multiplied by the scale)"""
        x = np.append(d, 0.0); k = {q: getattr(s, q) + x[cls[q]] for q in ("B", "h0", "h", "t0", "t", "cn")}; J = x[cls["J"]]; k["e0"] = s.e0 + x[cls["e0"]] * cls["sE"][:, :, None]; k["e"] = s.e + x[cls["e"]] * cls["sE"][:, :, None, None, None]
        for i, q in enumerate("wuv"): k[q] = getattr(s, q) + 0.5 * (J[i] + J[i].T)
        O = x[cls["O"]] * cls["sO"]; O = [O.reshape(2 * s.geo.L, -1)] if s.geo.mix else O; Phi = [np.linalg.qr(p + o @ p)[0] for p, o in zip(s.Phi, O)]; return PState(s.geo, *s.N, Phi, s.U, **k)
    def save(s, path, **extra): g = s.geo; np.savez(path + ".tmp.npz", geo=[g.lx, g.ly, g.lam, g.rh, g.rb, g.mix, g.walls], nel=s.N, Phi0=s.Phi[0], Phi1=s.Phi[-1], U=s.U, **{q: getattr(s, q) for q in s.KEYS}, **extra); os.replace(path + ".tmp.npz", path)

def load(path):
    d = dict(np.load(path)); g = Geo(*map(int, d["geo"])); n = tuple(map(int, d["nel"])) if "nel" in d else (d["Phi0"].shape[1], d["Phi1"].shape[1])
    return PState(g, *n, [d["Phi0"]] if g.mix else [d["Phi0"], d["Phi1"]], float(d["U"]), **{q: d[q] for q in PState.KEYS if q in d}), d

def tie(geo, freeze=(), **k):
    """class maps with running offsets, scales 1/sqrt(size of the class)"""
    c = geo.classes(**k); out = {}; n = 0; sc = []; rng = {}
    for q in ("B", "h0", "h", "O", "t0", "t", "e0", "e", "J", "cn"):
        lab, m = c[q]
        if q in freeze or m == 0: out[q] = np.full(lab.shape, -1, np.int32).copy(); continue
        out[q] = np.where(lab >= 0, lab + n, -1).astype(np.int32).copy(); cnt = np.bincount(lab[lab >= 0], minlength=m); sc.append(1 / np.sqrt(cnt)); rng[q] = (n, n + m); n += m
    out["sO"] = c["sO"].copy(); out["sE"] = c["sE"].copy(); out["n"] = n; out["ranges"] = rng; return out, np.concatenate(sc)

def hop(lat): A = np.zeros((lat.L, lat.L)); [np.add.at(A, (np.arange(lat.L), lat.nn[:, d]), 1.0) for d in range(4)]; return A
def expA(A, t): e, v = np.linalg.eigh(A); return (v * np.exp(t * e)) @ v.T

def start(lx, ly, nup, lam, mfp, tau=0.3, u=1.0, w=None, us=None, rh=2, rb=3, U=8.0, mix=0):
    """e^{-tau K / 2} e^{-u n_opposite} e^{-tau K / 2} on unpaired mean-field stripe orbitals (mix: order in the x-y plane)."""
    g = Geo(lx, ly, lam, rh, rb, mix); l = g.lat; A = mf.hmf(l, [*mfp[:7], 0, 0, 0], lam, -0.5); L = l.L; X = expA(hop(l), tau / 2); hu, hd = A[:L, :L], -A[L:, L:]; Phi = []; gaps = []
    if mix: hm = np.diag(np.diag(hu - hd) / 2); h2 = np.block([[(hu + hd) / 2, hm], [hm, (hu + hd) / 2]]); e, v = np.linalg.eigh(h2); Phi = [np.linalg.qr(np.kron(np.eye(2), X) @ v[:, :2 * nup])[0]]; gaps = [e[2 * nup] - e[2 * nup - 1]]
    else:
        for h in (hu, hd): e, v = np.linalg.eigh(h); Phi.append(np.linalg.qr(X @ v[:, :nup])[0]); gaps.append(e[nup] - e[nup - 1])
    B = np.broadcast_to(X[np.arange(L)[:, None], g.nbB][None], (2, L, g.KB)).copy(); h0 = np.zeros((2, L, 4)); h0[0, :, [2, 3]] = -u; h0[1, :, [1, 3]] = -u
    return PState(g, nup, nup, Phi, U, B=B, h0=h0, w=np.zeros((L, L)) if w is None else w, u=np.zeros((L, L)) if us is None else us), gaps
