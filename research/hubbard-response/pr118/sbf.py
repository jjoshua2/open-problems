"""Stripe backflow with two spin branches (sbf.cpp). Parameters as in upstream PR #118 (scidis-discoveries, MIT), on any 6 x 16k torus."""
import ctypes, os, numpy as np
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libsbf.so")); C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
P = lambda a: None if a is None else a.ctypes.data_as(VP)
class Tab(ctypes.Structure): _fields_ = [(k, VP) for k in ("vn", "vs", "g", "dh", "gate", "sec", "thi", "F")]
class Model(ctypes.Structure): _fields_ = [("L", C), ("N", C), ("nball", C), ("K", C), ("U", D), ("n0", D), ("nn", VP), ("ball", VP), ("shell", VP), ("p", Tab), ("pp", Tab), ("pm", Tab), ("eps", D), ("G", VP), ("B", VP), ("w", VP), ("c0", D), ("nsh", C), ("single", C)]
class Geo:
    def __init__(s, lx, ly):
        s.lx, s.ly = lx, ly; L = s.L = lx * ly; xy = np.indices((lx, ly)).reshape(2, -1).T; s.xy = xy; size = np.array([lx, ly]); ar = (xy[:, None] + np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])) % size; s.nn = (ar @ [ly, 1]).astype(np.int32).copy()
        d = np.abs(xy[:, None] - xy); a, b = np.minimum(d, size - d).transpose(2, 0, 1); s.dist = a + b; m = ly // 2 + 1; s.nsh = (lx // 2 + 1) * m; s.shell = ((m * a + b - 1) % s.nsh).astype(np.int32).copy()   # onsite last
        k = int((s.dist[0] <= 3).sum()); s.ball = np.argsort(s.dist, 1, kind="stable")[:, :k].astype(np.int32).copy()
        x, y = xy.T; af = (-1.0) ** (x + y); z = np.array([np.ones(L), np.cos(np.pi * y / 4), np.cos(np.pi * y / 2), af, af * np.cos(np.pi * y / 8), af * np.cos(np.pi * y / 4)]); s.mod = 0.5 * (z[:, :, None] + np.array([1, 1, 1, -1, -1, -1])[:, None, None] * z[:, None, :])
KEYS = ("v_nn_shell", "v_ss_shell", "g_gutzwiller", "g_dh", "gate", "second", "third", "f_r")
class State:
    def __init__(s, geo, N, reference, U=8.0, single=False, tangent=None, w=None, **k):
        s.geo, s.N, s.U, s.single, s.w = geo, N, U, single, w; s.ref = np.array(reference, float, order="C"); s.k = {q: np.array(k[q], float, order="C") for q in KEYS}; s.tan = tangent; s.keep = []
    def tab(s, k):
        g = s.geo; pad = lambda v: np.append(v, 0.0)[g.shell].copy(); a = [pad(k["v_nn_shell"]), pad(k["v_ss_shell"]), k["g_gutzwiller"], k["g_dh"], k["gate"], k["second"], k["third"], s.ref + np.einsum("hij,hij->ij", k["f_r"][:, g.shell], g.mod)]; a = [np.ascontiguousarray(x, np.float64) for x in a]; s.keep.append(a); return Tab(*[P(x) for x in a])
    def F(s): return s.ref + np.einsum("hij,hij->ij", s.k["f_r"][:, s.geo.shell], s.geo.mod)
    def model(s, eps=1e-5):
        g = s.geo; s.keep = []; m = Model(); m.L, m.N, m.nball, m.U, m.n0, m.nsh, m.single = g.L, s.N, g.ball.shape[1], s.U, 2 * s.N / g.L, g.nsh, int(s.single); m.nn, m.ball, m.shell = P(g.nn), P(g.ball), P(g.shell); m.p = s.tab(s.k)
        if s.tan is not None:
            m.K = 1; m.eps = eps; m.pp = s.tab({q: s.k[q] + eps * s.tan[q] for q in KEYS}); m.pm = s.tab({q: s.k[q] - eps * s.tan[q] for q in KEYS})
            k = g.xy * (2 * np.pi / np.array([g.lx, g.ly])); e = -2 * np.cos(k).sum(1); e -= np.sort(e)[s.N - 1]; G, B = filt(g, e), filt(g, -e); W = np.ascontiguousarray(s.w, np.float64).reshape(20, g.nsh).copy(); s.keep += [G, B, W]; m.G, m.B, m.w = P(G), P(B), P(W)
        return m
    def run(s, conf, rng, burn=0, ns=1, thin=1, pex=0.25, eloc=True):
        nc = len(conf); oc = np.empty((ns, nc, 2 * s.geo.L), np.int8); oe = np.empty((ns, nc)) if eloc else None; ol = np.empty((ns, nc)); info = np.zeros(2); m = s.model(); lib.srun(ctypes.byref(m), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pex), P(oc), P(oe), P(ol), P(info)); return oc, oe, ol, info
    def grad(s, conf, cls=None):
        if cls is None: cls = fclasses(s.geo)[0]
        cls = np.ascontiguousarray(cls, np.int32); nF = int(cls.max()) + 1; n = len(conf); conf = np.ascontiguousarray(conf, np.int8); O = np.empty((n, 2 * (s.geo.nsh - 1) + 189 + nF), np.float32); l = np.empty(n); m = s.model(); lib.sgrad(ctypes.byref(m), C(n), P(conf), P(cls), C(nF), P(O), P(l)); return O, l
    def basis(s, conf, h=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); f = np.empty((n, 44)); hf = np.empty((n, 44)) if h else None; l = np.empty(n); m = s.model(); lib.sbasis(ctypes.byref(m), C(n), P(conf), P(f), P(hf), P(l)); return f, hf, l
def fclasses(g):
    """labels of the entries of F that the symmetry of the stripe makes equal: mirrors, and the odd moves (one step along x, half a spin period along y) that swap the spins"""
    L = g.L; x, y = g.xy.T; S = lambda a, b: (a % g.lx) * g.ly + b % g.ly; lab = np.arange(L * L); a, b = np.divmod(lab, L)
    maps = [S(-x, y)[a] * L + S(-x, y)[b], S(x, -y)[a] * L + S(x, -y)[b], S(x + 1, y)[b] * L + S(x + 1, y)[a], S(x, y + 8)[b] * L + S(x, y + 8)[a]]
    while True:
        new = lab.copy()
        for m in maps: t = new.copy(); np.minimum.at(new, m, t); new = np.minimum(new, new[m])
        if (new == lab).all(): break
        lab = new
    u, i = np.unique(lab, return_inverse=True); return i.reshape(L, L).astype(np.int32), len(u)
def filt(g, v):                                                  # exp(-0.3 max(0, v(k))) as a matrix in real space
    k = g.xy * (2 * np.pi / np.array([g.lx, g.ly])); p = np.exp(-0.3 * np.maximum(0, v)); ph = np.exp(1j * (g.xy @ k.T)); return ((ph * p) @ ph.conj().T).real.copy(order="C") / g.L
def random_conf(g, n, N, seed):
    r = np.random.default_rng(seed); x = np.zeros((n, 2 * g.L), np.int8)
    for a in x: a[r.choice(g.L, N, False)] = 1; a[g.L + r.choice(g.L, N, False)] = 1
    return x
def seeds(n, seed): return np.random.default_rng(seed).integers(1, 2 ** 63, (n, 4), dtype=np.uint64).copy()
def split(o):                                                    # 475 numbers -> parameters, in the order of jax's ravel_pytree (sorted keys)
    sh = dict(f_r=(6, 36), g_dh=(2, 4), g_gutzwiller=(1,), gate=(2, 2, 5), second=(4, 4, 5), third=(4, 4, 5), v_nn_shell=(35,), v_ss_shell=(35,)); r = {}; i = 0
    for q in sorted(sh): n = int(np.prod(sh[q])); r[q] = np.array(o[i:i + n]).reshape(sh[q]); i += n
    assert i == len(o); return r
def load118(path="s118.npz", single=False, response=True):
    d = dict(np.load(path)); g = Geo(6, 16); s = State(g, 42, d["reference"], single=single, tangent=split(d["orbital"]) if response else None, w=d["response"] if response else None, **{q: d[q] for q in KEYS}); s.c0 = 1 - d["orbital"] @ d["mean"][:475] - d["response"].ravel() @ d["mean"][475:]; return s
def layout(g, nF): n = g.nsh - 1; o = [("v_nn_shell", (n,)), ("v_ss_shell", (n,)), ("g_gutzwiller", (1,)), ("g_dh", (2, 4)), ("gate", (2, 2, 5)), ("second", (4, 4, 5)), ("third", (4, 4, 5))]; return o
def updated(s, d, cls):
    """state after the step d on (tables, F classes)"""
    k = {q: v.copy() for q, v in s.k.items()}; i = 0
    for q, sh in layout(s.geo, 0): n = int(np.prod(sh)); k[q] += d[i:i + n].reshape(sh); i += n
    ref = s.F() + d[i:][cls]; k["f_r"] = np.zeros((6, s.geo.nsh)); return State(s.geo, s.N, ref, U=s.U, single=s.single, **k)
def save(s, path, **x): np.savez(path + ".tmp.npz", geo=[s.geo.lx, s.geo.ly], N=s.N, U=s.U, single=s.single, reference=s.F(), **{**s.k, "f_r": np.zeros((6, s.geo.nsh))}, **x); os.replace(path + ".tmp.npz", path)
def load(path):
    d = dict(np.load(path)); g = Geo(*map(int, d["geo"])); return State(g, int(d["N"]), d["reference"], U=float(d["U"]), single=bool(d["single"]), **{q: d[q] for q in KEYS}), d
