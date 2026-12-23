"""Propagator backflow on an unpaired stripe with in-plane moments (tbf.cpp), as in Liu and Zhang, arXiv:2612.11302. One determinant over both spins.
Parameters are tied by the symmetry of a bond-centred stripe: Tx and T_lam (each with down -> -down), both reflections, up <-> down."""
import ctypes, os, numpy as np, hubbf as H, pbf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libtbf.so")); P = H.P; C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
KEYS = ("Phi", "B", "h0", "h", "w", "u", "v"); FL = np.array([0, 2, 1, 3])

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("K", C), ("KB", C), ("U", D), ("nn", VP), ("nb", VP), ("nbB", VP)] + [(k, VP) for k in KEYS]

class Geo(pbf.Geo):
    """rh: range of the field (0 = onsite only), rb: range of the hopping gate"""
    def __init__(s, lx, ly, lam, rh=0, rb=4):
        super().__init__(lx, ly, min(lam, ly), max(rh, 1), rb); s.rh, s.lam = rh, lam; l, S = s.lat, s.S; I = np.arange(s.L); un = lam >= ly       # lam >= ly: uniform order, no domain walls
        if rh == 0: s.nb, s.K = np.zeros((s.L, 1), np.int32), 0
        s.sym = [(S(l.x + 1, l.y), 0, 1), (S(l.x, l.y + (1 if un else lam)), 0, int(un or lam % 2 == 0)), (S(-l.x, l.y), 0, 0), (S(l.x, -1 - l.y), 0, int(un)), (I, 1, 0)]      # site map, swap spins, sign on down

def signed(n, maps):
    """classes of n elements under maps (target, sign): label (-1 where symmetry forces zero), sign, number"""
    M = [np.concatenate([np.where(g > 0, t, t + n), np.where(g > 0, t + n, t)]) for t, g in maps]; lab = np.arange(2 * n)
    while True:
        new = lab.copy()
        for m in M: np.minimum.at(new, m, new); new = np.minimum(new, new[m])
        if (new == lab).all(): break
        lab = new
    p, q = lab[:n], lab[n:]; key = np.where(p == q, -1, np.minimum(p, q)); u, inv = np.unique(key, return_inverse=True); off = int(u[0] == -1)
    return (inv.reshape(-1) - off).astype(np.int32), np.where(p < q, 1, -1).astype(np.float32), len(u) - off

def classes(g, freeze=(), orbr=None):
    """class maps with running offsets, weights and class sizes. B: distance classes shared by all sites; O: every symmetric mixing of spin orbitals."""
    L = g.L; r = np.ravel_multi_index; out = {}; n = 0; sizes = []
    def add(name, lab, sg, m):
        nonlocal n
        if name in freeze or m == 0: out[name] = np.full(lab.shape, -1, np.int32); out["g" + name] = np.ones(lab.shape, np.float32); return
        out[name] = np.where(lab >= 0, lab + n, -1).astype(np.int32).copy(); out["g" + name] = np.ascontiguousarray(sg, np.float32); sizes.append(np.bincount(lab[lab >= 0], minlength=m)); out["r" + name] = (n, n + m); n += m
    c = g.classes(orbr=0) if g.K else None
    a = np.indices((2, L, g.KB)); slot = np.full((L, L), -1); slot[np.arange(L)[:, None], g.nbB] = np.arange(g.KB); m = []
    for f, sw in g.uni: m.append((r((a[0] ^ sw, f[a[1]], slot[f[a[1]], f[g.nbB[a[1], a[2]]]]), (2, L, g.KB)).ravel(), np.ones(2 * L * g.KB)))
    lab, sg, k = signed(2 * L * g.KB, m); add("B", lab.reshape(a[0].shape), sg.reshape(a[0].shape), k)
    a = np.indices((2, L, 4)); m = [(r((a[0] ^ sw, f[a[1]], FL[a[2]] if sw else a[2]), (2, L, 4)).ravel(), np.ones(8 * L)) for f, sw in g.uni]
    lab, sg, k = signed(8 * L, m); add("h0", lab.reshape(a[0].shape), sg.reshape(a[0].shape), k)
    if g.K: lab, k = c["h"]; add("h", lab, np.ones(lab.shape), k)
    else: out["h"] = np.full((2, L, 1, 4, 4), -1, np.int32)
    a = np.indices((2 * L, 2 * L)); t, i = a // L, a % L; m = []
    for f, sw, neg in g.sym: b = f[i] + L * (t ^ sw); m.append((r((b[0], b[1]), (2 * L, 2 * L)).ravel(), (np.where(neg & (t[0] ^ t[1]), -1, 1)).ravel()))
    lab, sg, k = signed(4 * L * L, m); add("O", lab.reshape(2 * L, 2 * L), sg.reshape(2 * L, 2 * L), k)
    a = np.indices((3, L, L)); m = [(r((a[0], a[2], a[1]), (3, L, L)).ravel(), np.ones(3 * L * L))] + [(r((a[0], f[a[1]], f[a[2]]), (3, L, L)).ravel(), np.ones(3 * L * L)) for f, sw in g.uni]
    lab, sg, k = signed(3 * L * L, m); add("J", lab.reshape(3, L, L), sg.reshape(3, L, L), k)
    out["n"] = n; out["size"] = np.concatenate(sizes); return out

class State:
    def __init__(s, geo, N, Phi, U=8.0, **k):
        s.geo, s.N, s.U = geo, N, U; L = geo.L; z = dict(Phi=(2 * L, N), B=(2, L, geo.KB), h0=(2, L, 4), h=(2, L, max(geo.K, 1), 4, 4), w=(L, L), u=(L, L), v=(L, L)); k["Phi"] = Phi
        for q in KEYS: setattr(s, q, np.array(k[q] if q in k else np.zeros(z[q]), np.float64, order="C")); assert getattr(s, q).shape == z[q], q
    def pars(s):
        g = s.geo; p = Pars(); p.L, p.N, p.K, p.KB, p.U = g.L, s.N, g.K, g.KB, s.U
        for q in ("nn", "nb", "nbB"): setattr(p, q, getattr(g, q).ctypes.data)
        for q in KEYS: setattr(p, q, getattr(s, q).ctypes.data)
        return p
    def run(s, conf, rng, burn=0, ns=1, thin=1, pswap=0.35, pany=0.05, every=4, single=True, eloc=True):
        """advances conf and rng in place; returns configurations (ns, chains, L), energies, log|psi|, (acceptance, worst drift, failures)"""
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(3); p = s.pars()
        lib.trun(C(int(single)), ctypes.byref(p), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pswap), D(pany), C(every), P(oc), P(oe if eloc else None), P(ol), P(info)); return oc, oe, ol, info
    def evaluate(s, conf, cls=None, eloc=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32); p = s.pars(); O = None; nP = 0; a = [None] * 7
        if cls is not None: nP = cls["n"]; O = np.empty((n, nP), np.float32); a = [cls[k] for k in ("B", "gB", "h0", "h", "O", "gO", "J")]
        bad = lib.teval(ctypes.byref(p), C(n), P(conf), P(e), P(l), P(sg), C(nP), *[P(q) for q in a], P(O)); return e, l, sg, O, bad
    def updated(s, cls, d, ortho=True):
        x = np.append(d, 0.0); k = {q: getattr(s, q) + x[cls[q]] * cls.get("g" + q, 1.0) for q in ("B", "h0", "h")}; J = x[cls["J"]]
        for i, q in enumerate("wuv"): k[q] = getattr(s, q) + J[i]
        F = s.Phi + (x[cls["O"]] * cls["gO"]) @ s.Phi; return State(s.geo, s.N, np.linalg.qr(F)[0] if ortho else F, s.U, **k)
    def save(s, path, **extra): g = s.geo; np.savez(path + ".tmp.npz", geo=[g.lx, g.ly, g.lam, g.rh, g.rb], U=s.U, **{q: getattr(s, q) for q in KEYS}, **extra); os.replace(path + ".tmp.npz", path)

def load(path): d = dict(np.load(path)); g = Geo(*map(int, d["geo"])); return State(g, d["Phi"].shape[1], d["Phi"], float(d["U"]), **{q: d[q] for q in KEYS[1:]}), d

def start(lx, ly, nel, lam, tau=0.4, u=1.0, amp=0.5, m=0.5, rh=0, rb=4, U=8.0):
    """bond-centred stripe of charge period lam, spin period 2 lam, moments along x; Jastrow zero apart from the onsite charge term"""
    g = Geo(lx, ly, lam, rh, rb); l, L = g.lat, g.L; A = pbf.hop(l); y = l.y + 0.5; q = 2 * np.pi / lam; X = pbf.expA(A, tau / 2)
    F = np.kron(np.eye(2), -A + np.diag(amp * np.cos(q * y))); mom = np.diag(m * (-1.0) ** (l.x + l.y) * np.sin(q * y / 2)); F[:L, L:] += mom; F[L:, :L] += mom
    e, v = np.linalg.eigh(F); Phi = np.linalg.qr(np.kron(np.eye(2), X) @ v[:, :nel])[0]; h0 = np.zeros((2, L, 4)); h0[0, :, [2, 3]] = -u; h0[1, :, [1, 3]] = -u
    B = np.broadcast_to(X[np.arange(L)[:, None], g.nbB][None], (2, L, g.KB)); return State(g, nel, Phi, U, B=B, h0=h0), e[nel] - e[nel - 1]
