"""Python side of engine3.cpp.  States are the parameter dictionaries of jstate3.init(); x has shape (..., N, 3)."""
import ctypes as ct, os, subprocess, tempfile, numpy as np, jstate3 as js
HERE = os.path.dirname(os.path.abspath(__file__)); KEYS = ("u", "h", "p", "ps", "fg", "fv", "ft", "fs", "f0", "orb", "flow", "lift"); LIB = {}; NP = 82 + js.NL
class CC(ct.Structure): _fields_ = [(a, ct.c_double) for a in ("rs", "L", "k", "K", "v0")] + [(a, ct.c_int) for a in ("nsh", "norb", "nvw")] + [(a, ct.c_void_p) for a in ("sh", "shi", "orb", "oi", "vw", "vc")] + [(a, ct.c_int) for a in ("nem", "nli", "ncl")] + [(a, ct.c_void_p) for a in ("oc", "em", "li")]
def lib(N):
    if N not in LIB:
        so, src = f"{HERE}/engine3_{N}.so", f"{HERE}/engine3.cpp"
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["g++", "-Ofast", "-march=native", "-fopenmp", "-shared", "-fPIC", "-std=c++17", f"-DNE={N}", src, "-o", so], check=True)
        l = ct.CDLL(so); p, d, i, n = ct.c_void_p, ct.c_double, ct.c_int, ct.c_long; l.evaluate.argtypes = [p, p, d, n, p, p, p]; l.factors.argtypes = [p, p, p, p, n, p, i, d, n, p, p]; l.derivs.argtypes = [p, p, n, p, p]; l.sample.argtypes = [p, p, p, p, d, n, n, i, i, i, d, d, p, p, p]; assert l.sizes(0) == NP and l.sizes(1) == ct.sizeof(CC) and l.sizes(2) == N; LIB[N] = l
    return LIB[N]
f8 = lambda a: np.ascontiguousarray(a, dtype=float); ptr = lambda a: a.ctypes.data
class Gas:
    def __init__(s, N, rs, vm=40, reach=None):
        s.C, s.c, s.keep = s.cell(N, rs, vm, reach); s.Ci, s.ci, s.keepi = s.cell(N, rs, 10, reach); s.N, s.H, s.l, s.K = N, 3 * N, lib(N), s.C.K  # the factor needs the potential only roughly: fewer waves
    def cell(s, N, rs, vm, reach):
        C = js.Cell(N, rs, vm, reach); i4 = lambda a: np.ascontiguousarray(a, dtype=np.int32); keep = [i4(C.sh), i4(C.shi), f8(C.orb), i4(np.concatenate([-np.ones(1 + len(C.occ)), C.pi])), i4(C.vw), f8(C.vc), i4(C.occupied), i4(C.empty), i4(C.lifts)]
        return C, CC(C.rs, C.L, C.k, C.K, C.v0, len(C.sh), len(C.orb), len(C.vw), *map(ptr, keep[:6]), len(C.empty), len(C.lifts), len(C.classes), *map(ptr, keep[6:])), keep
    def flat(s, P): return np.concatenate([np.ravel(np.asarray(P[k], float)) for k in KEYS])
    def unflat(s, v): o, i = {}, 0; z = js.init(); return {k: np.array(v[(a := sum(z[q].size for q in KEYS[:n])):a + z[k].size]).reshape(z[k].shape) for n, k in enumerate(KEYS)}
    def ev(s, P, x, a0=0.):
        """dict of log|psi|, sign, Laplacian, V, squared gradient, E, and the gradient"""
        x = f8(x); sh = x.shape[:-2]; m = int(np.prod(sh)); o = np.empty((m, 6)); g = np.empty((m, s.H)); p = s.flat(P); s.l.evaluate(ct.byref(s.c), ptr(p), a0, m, ptr(x), ptr(o), ptr(g)); return dict(zip(("val", "sign", "lap", "V", "g2", "E"), np.moveaxis(o.reshape(*sh, 6), -1, 0)), grad=g.reshape(*sh, s.N, 3))
    def derivs(s, P, x):
        """d log|psi| / d parameter, in the order of flat()"""
        x = f8(x); m = x.size // s.H; o = np.empty((m, NP)); p = s.flat(P); s.l.derivs(ct.byref(s.c), ptr(p), m, ptr(x), ptr(o)); return o
    def factor(s, P, D, x, nd=8, h=1e-3, seed=0, front=None, grad=False):
        """A, |grad A|^2 and, with nd = 0, the Laplacian of A and grad A . grad log psi.  D = (S, w, m, c, a0)"""
        x = f8(x); sh = x.shape[:-2]; m = int(np.prod(sh)); o = np.empty((m, 4)); g = np.empty((m, s.H)) if grad else None; p, q, D = s.flat(P), s.flat(front or P), f8(D); s.l.factors(ct.byref(s.ci), ptr(p), ptr(q), ptr(D), m, ptr(x), nd, h, seed, ptr(o), ptr(g) if grad else None); o = np.moveaxis(o.reshape(*sh, 4), -1, 0); return (o, g.reshape(*sh, s.N, 3)) if grad else o
    def sample(s, P, x, seed, burn, draws, thin, tau, T=0., D=(0, 1, 0, 1, 0), ref=None, guide=0.):
        x = f8(x).copy(); m = len(x); xs = np.empty((m, draws, s.N, 3)); a = np.empty((m, 2)); p, q, D = s.flat(P), s.flat(ref or P), f8(D); s.l.sample(ct.byref(s.ci), ptr(p), ptr(q), ptr(D), T, m, seed, burn, draws, thin, tau, guide, ptr(x), ptr(xs), ptr(a)); return xs, a.mean(0)
    def start(s, m, seed): return np.random.default_rng(seed).random((m, s.N, 3)) * s.C.L
def load(path, *more):
    """parameters of a stored state; files from before the lifts have none"""
    z = np.load(path); P = {k: z[k] if k in z.files else np.zeros_like(js.init()[k]) for k in KEYS}; return (P, *(z[k] for k in more)) if more else P
