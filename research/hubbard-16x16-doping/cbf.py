"""Conditioned fermion circuits on an unpaired stripe (cbf.cpp): propagator backflow plus a full nearest-neighbour field, a spin-mixing gate,
conditioned inner hopping and an outer hopping kernel resolved by the occupations at both ends. Same interface as tbf.State."""
import ctypes, os, numpy as np, hubbf as H, pbf, tbf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libcbf.so")); P = H.P; C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
TAB = dict(b=None, f0=(1024,), fm=(1024,), hop=(4, 4, 4), kap=(5, 2, 4), ja=(1024,)); KEYS = ("Phi", "b", "f0", "fm", "hop", "kap", "ja", "prof", "w", "u", "v"); FL = tbf.FL; Geo = tbf.Geo
S5 = np.array(np.unravel_index(np.arange(1024), (4,) * 5))[::-1]; enc = lambda a: sum(4 ** i * a[i] for i in range(5)); REF = [enc(S5[[0, 2, 1, 3, 4]]), enc(S5[[0, 1, 2, 4, 3]])]; SWP = enc(FL[S5])

class Pars(ctypes.Structure):
    _fields_ = [("L", C), ("N", C), ("KB", C), ("U", D), ("nn", VP), ("nbB", VP)] + [(k, VP) for k in KEYS] + [("t2", D), ("dg", VP), ("sB", VP), ("sn", VP), ("sd", VP)]

def edges(g, ax, ay):
    """make the cell antiperiodic along x (ax) and / or y (ay): every hop across that edge changes sign. Only the paired engines (ppf.cpp, prf.cpp) use these signs.
    g.wrap[i, j] is the sign of the shortest way from i to j; g.half marks pairs half a cell apart along an antiperiodic direction, which have no shortest way"""
    l = g.lat; g.ax, g.ay = int(ax), int(ay); dx = l.x[None] - l.x[:, None]; dy = l.y[None] - l.y[:, None]; wrap = lambda d, n: abs((d + n // 2) % n - n // 2 - d) // n % 2; g.wrap = (-1.0) ** (g.ax * wrap(dx, g.lx) + g.ay * wrap(dy, g.ly))
    g.half = (bool(ax) & (2 * abs(dx) == g.lx)) | (bool(ay) & (2 * abs(dy) == g.ly)); r = np.arange(g.L)[:, None]; g.sB, g.sn, g.sd = (np.ascontiguousarray(g.wrap[r, nb]) for nb in (g.nbB, g.nn, H.Lattice(g.lx, g.ly, 8).nb[:, 4:])); return g
def lab(n, maps): return tbf.signed(n, [(m, np.ones(n)) for m in maps])[::2]
def classes(g, freeze=()):
    """class maps with running offsets. Every table is shared by all sites and both spins; reflections tie its entries.
    freeze: names of tables held fixed; "fm1" lets the spin mixing depend on the state of its own site only, "star" does the same for the field and holds ja"""
    old = tbf.classes(g, freeze=("B", "h0")); L = g.L; r = np.ravel_multi_index; out = {}; n = 0; sizes = []
    def add(name, l, m, sg=None):
        nonlocal n
        if name in freeze: out[name] = np.full(l.shape, -1, np.int32); return
        out[name] = np.where(l >= 0, l + n, -1).astype(np.int32).copy(); sizes.append(np.bincount(l[l >= 0], minlength=m)); out["r" + name] = (n, n + m); n += m
    d = pbf.disp(g.lx, g.ly, g.rb); ix = {k: i for i, k in enumerate(d)}; add("b", *lab(g.KB, [np.array([ix[divmod(int(g.S(-a, b)), g.ly)] for a, b in d]), np.array([ix[divmod(int(g.S(a, -b)), g.ly)] for a, b in d])]))
    add("f0", *((np.arange(1024) & 3, 4) if "star" in freeze else lab(1024, REF))); add("fm", *((np.arange(1024) & 3, 4) if "fm1" in freeze else lab(1024, REF))); a = np.indices((4, 4, 4)); pd = np.array([[1, 0, 2, 3], [0, 1, 3, 2]]); add("hop", *lab(64, [r((q[a[0]], a[1], a[2]), (4, 4, 4)).ravel() for q in pd])); out["hop"] = out["hop"].reshape(4, 4, 4)
    a = np.indices((5, 2, 4)); ps = np.array([[0, 2, 1, 3, 4], [0, 1, 2, 4, 3]]); l, m = lab(40, [r((q[a[0]], a[1], a[2]), (5, 2, 4)).ravel() for q in ps]); l = l.reshape(5, 2, 4).copy(); l[:, 0, 0] = -1; l[0][:, [0, 2]] = -1; u, i = np.unique(l, return_inverse=True); add("kap", i.reshape(5, 2, 4) - 1, len(u) - 1)   # reference: single electron onto an empty site
    if "star" in freeze: freeze = tuple(freeze) + ("ja",)       # "star": field read off the site alone, no table factor in the amplitude
    add("ja", *lab(1024, REF + [SWP]))
    for k in ("O", "J"): q = old[k]; s = old["r" + k]; add(k, np.where(q >= 0, q - s[0], -1), s[1] - s[0])
    out["gO"] = old["gO"]
    if hasattr(g, "wrap"): out["gO"] = (old["gO"] * np.tile(np.where(g.half, 0, g.wrap), (2, 2))).astype(old["gO"].dtype)
    out["n"] = n; out["size"] = np.concatenate(sizes); return out

class State:
    def __init__(s, geo, N, Phi, b, U=8.0, t2=0.0, **k):
        s.geo, s.N, s.U, s.t2 = geo, N, U, float(t2); L = geo.L; l = geo.lat; s.dg = np.ascontiguousarray(H.Lattice(geo.lx, geo.ly, 8).nb[:, 4:]); z = dict(TAB, b=(geo.KB,), Phi=(2 * L, N), prof=(L,), w=(L, L), u=(L, L), v=(L, L)); k.update(Phi=Phi, b=b)
        k.setdefault("prof", (-1.0) ** (l.x + l.y) * np.sign(np.sin(np.pi * (l.y + .5) / geo.lam)))
        for q in KEYS: setattr(s, q, np.array(k[q] if q in k else np.zeros(z[q]), np.float64, order="C")); assert getattr(s, q).shape == z[q], q
    def pars(s):
        g = s.geo; p = Pars(); p.L, p.N, p.KB, p.U = g.L, s.N, g.KB, s.U; p.t2, p.dg = s.t2, s.dg.ctypes.data; p.nn, p.nbB = g.nn.ctypes.data, g.nbB.ctypes.data
        for q in KEYS: setattr(p, q, getattr(s, q).ctypes.data)
        for q in ("sB", "sn", "sd") if hasattr(g, "wrap") else (): setattr(p, q, getattr(g, q).ctypes.data)
        return p
    def run(s, conf, rng, burn=0, ns=1, thin=1, pswap=0.35, pany=0.05, every=4, single=True, eloc=True):
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(3); p = s.pars()
        assert not hasattr(s.geo, "wrap"), "antiperiodic edges need the paired engine"; lib.crun(C(int(single)), ctypes.byref(p), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pswap), D(pany), C(every), P(oc), P(oe if eloc else None), P(ol), P(info)); return oc, oe, ol, info
    def evaluate(s, conf, cls=None, eloc=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32); p = s.pars(); O = None; nP = 0; a = [None] * 9
        if cls is not None: nP = cls["n"]; O = np.empty((n, nP), np.float32); a = [cls[k] for k in ("b", "f0", "fm", "hop", "kap", "ja", "O", "gO", "J")]
        assert not hasattr(s.geo, "wrap"), "antiperiodic edges need the paired engine"; bad = lib.ceval(ctypes.byref(p), C(n), P(conf), P(e), P(l), P(sg), C(nP), *[P(q) for q in a], P(O)); return e, l, sg, O, bad
    def updated(s, cls, d, ortho=True):
        x = np.append(d, 0.0); k = {q: getattr(s, q) + x[cls[q]] for q in TAB}; J = x[cls["J"]]
        for i, q in enumerate("wuv"): k[q] = getattr(s, q) + J[i]
        F = s.Phi + (x[cls["O"]] * cls["gO"]) @ s.Phi; return State(s.geo, s.N, np.linalg.qr(F)[0] if ortho else F, U=s.U, t2=s.t2, prof=s.prof, **k)
    def save(s, path, **extra): g = s.geo; np.savez(path + ".tmp.npz", kind="cbf", geo=[g.lx, g.ly, g.lam, 0, g.rb], anti=[getattr(g, "ax", 0), getattr(g, "ay", 0)], U=s.U, t2=s.t2, **{q: getattr(s, q) for q in KEYS}, **extra); os.replace(path + ".tmp.npz", path)

def lift(st):
    """the same state as a tbf onsite-field state"""
    assert st.geo.K == 0; return State(st.geo, st.N, st.Phi, st.B[0, 0], U=st.U, f0=st.h0[0, 0][np.arange(1024) % 4], w=st.w, u=st.u, v=st.v)
def load(path):
    d = dict(np.load(path))
    if "kind" not in d: st, d = tbf.load(path); return lift(st), {k: d[k] for k in ("x", "rng", "it") if k in d}
    g = Geo(*map(int, d["geo"])); g = edges(g, *d["anti"]) if np.any(d.get("anti", 0)) else g; return State(g, d["Phi"].shape[1], d["Phi"], d["b"], U=float(d["U"]), t2=float(d.get("t2", 0)), **{q: d[q] for q in KEYS[2:]}), d
