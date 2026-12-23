"""Python side of engine.cpp. Positions in units of rs, energies in microhartree per electron."""
import ctypes as ct, os, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
N = int(os.environ.get("NE", 26)); H = 2 * N; SO = f"{HERE}/engine{N}.so"
if not os.path.exists(SO) or os.path.getmtime(SO) < max(os.path.getmtime(f"{HERE}/{a}") for a in ("engine.cpp", "exchange.h", "clock.h", "cheap.h", "fields.h")): subprocess.run(["bash", HERE + "/build.sh", str(N)], check=True)
lib = ct.CDLL(SO)
P = ct.c_void_p; D = ct.c_double; I = ct.c_int
lib.evaluate.argtypes = [D, P, P, P, I, I, I, P, P, P]; lib.evaluate.restype = None
lib.parts.argtypes = [D, P, P, P, I, I, I, P, P, P, P]; lib.parts.restype = None
lib.values.argtypes = [D, P, P, P, I, I, I, P, P]; lib.values.restype = None
lib.vmc.argtypes = [D, P, P, P, I, I, I, ct.c_long, I, I, I, D, P, P, P, P]; lib.vmc.restype = None
lib.dmc.argtypes = [D, P, P, P, I, I, I, ct.c_long, D, D, I, I, P, P]; lib.dmc.restype = None
lib.dvmc.argtypes = [D, P, P, P, P, P, P, I, I, P, I, ct.c_long, I, I, I, D, P, P, P]; lib.dvmc.restype = None
lib.svmc.argtypes = [D, P, P, P, P, P, P, I, I, P, I, ct.c_long, I, I, I, I, D, P, P, P]; lib.svmc.restype = None
lib.cheap_eval.argtypes = [D, P, P, P, I, I, P, P, I, P, P, P]; lib.cheap_eval.restype = None
lib.cheap_svmc.argtypes = [D, P, P, P, I, I, P, P, I, ct.c_long, I, I, I, I, D, P, P, P]; lib.cheap_svmc.restype = None
lib.denergy.argtypes = [D, P, P, P, P, P, P, I, I, P, I, P, I, D, P]; lib.denergy.restype = None
lib.clocks.argtypes = [D, P, P, P, I, I, P, I, P, I, D, P, P, P]; lib.clocks.restype = None
L = np.sqrt(N * np.pi)
PARENT = os.environ.get("PARENT26", "/home/user/hpf/research/heg-periodic-fields")

def f8(a): return np.ascontiguousarray(a, dtype=np.float64)

class State:
    def __init__(self, rs, base, field, node=(), kind=1):
        self.rs = float(rs); self.b = f8(base); self.f = f8(field)
        c = np.zeros(64); c[:len(node)] = node; self.c = c; self.kind = kind
    def copy(self, **kw):
        s = State(self.rs, self.b, self.f, self.c, self.kind)
        for k, v in kw.items(): setattr(s, k, v)
        return s
    def with_c(self, d, kind=None):
        s = self.copy(c=self.c.copy());
        for k, v in d.items(): s.c[k] = v
        if kind is not None: s.kind = kind
        return s
    def ev(self, x):
        x = f8(x).reshape(-1, H); o = np.empty((len(x), 6)); g = np.empty((len(x), H))
        lib.evaluate(self.rs, self.b.ctypes.data, self.f.ctypes.data, self.c.ctypes.data, 64, self.kind, len(x), x.ctypes.data, o.ctypes.data, g.ctypes.data)
        return o, g
    def parts(self, x):
        x = f8(x).reshape(-1, H); m = len(x); o = np.empty((m, 6)); a = np.empty((m, H)); b = np.empty((m, H))
        lib.parts(self.rs, self.b.ctypes.data, self.f.ctypes.data, self.c.ctypes.data, 64, self.kind, m, x.ctypes.data, o.ctypes.data, a.ctypes.data, b.ctypes.data)
        return o, a, b
    def val(self, x):
        x = f8(x).reshape(-1, H); o = np.empty((len(x), 2))
        lib.values(self.rs, self.b.ctypes.data, self.f.ctypes.data, self.c.ctypes.data, 64, self.kind, len(x), x.ctypes.data, o.ctypes.data)
        return o
    def vmc(self, x, seed, burn, count, thin, step=.15):
        x = f8(x).reshape(-1, H).copy(); m = len(x); xs = np.empty((m, count, H)); os_ = np.empty((m, count, 6)); a = np.empty(m)
        lib.vmc(self.rs, self.b.ctypes.data, self.f.ctypes.data, self.c.ctypes.data, 64, self.kind, m, seed, burn, count, thin, step, x.ctypes.data, xs.ctypes.data, os_.ctypes.data, a.ctypes.data)
        return xs, os_, a

def _ref(r): return r.b.ctypes.data, r.f.ctypes.data, r.c.ctypes.data
def dvmc(s, tw, x, seed, burn, count, thin, step=.13, ref=None):
    x = f8(x).reshape(-1, H).copy(); m = len(x); xs = np.empty((m, count, H)); a = np.empty(m); tw = f8(tw)
    lib.dvmc(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, *_ref(ref or s), 64, s.kind, tw.ctypes.data, m, seed, burn, count, thin, step, x.ctypes.data, xs.ctypes.data, a.ctypes.data); return xs, a
def svmc(s, tw, x, seed, burn, count, thin, step=.13, ref=None, sub=8):
    """like dvmc, but the factor is tested once per `sub` moves of the state in front; acceptance columns: cheap moves, factor tests"""
    x = f8(x).reshape(-1, H).copy(); m = len(x); xs = np.empty((m, count, H)); a = np.empty((m, 2)); tw = f8(tw)
    lib.svmc(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, *_ref(ref or s), 64, s.kind, tw.ctypes.data, m, seed, burn, count, thin, sub, step, x.ctypes.data, xs.ctypes.data, a.ctypes.data); return xs, a
def cheap_eval(s, par, tw, x):
    """B, |grad log phi|^2, chi and grad log phi of the cheap factor (par from cheap.pack)"""
    x = f8(x).reshape(-1, H); o = np.empty((len(x), 3)); g = np.empty((len(x), H)); par, tw = f8(par), f8(tw)
    lib.cheap_eval(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, s.kind, par.ctypes.data, tw.ctypes.data, len(x), x.ctypes.data, o.ctypes.data, g.ctypes.data); return o, g
def cheap_svmc(s, par, tw, x, seed, burn, count, thin, step=.13, sub=8):
    x = f8(x).reshape(-1, H).copy(); m = len(x); xs = np.empty((m, count, H)); a = np.empty((m, 2)); par, tw = f8(par), f8(tw)
    lib.cheap_svmc(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, s.kind, par.ctypes.data, tw.ctypes.data, m, seed, burn, count, thin, sub, step, x.ctypes.data, xs.ctypes.data, a.ctypes.data); return xs, a
def denergy(s, tw, x, h=1e-3, nd=0, ref=None):
    x = f8(x); sh = x.shape[:-1]; x = x.reshape(-1, H); o = np.empty((len(x), 5)); tw = f8(tw)
    lib.denergy(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, *_ref(ref or s), 64, s.kind, tw.ctypes.data, len(x), x.ctypes.data, nd, h, o.ctypes.data); return o.reshape(*sh, 5)
def clocks(s, tw, x, h=1e-4, nd=0):
    x = f8(x).reshape(-1, H); tw = f8(tw); n = int(tw[0]); e = np.empty(len(x)); a = np.empty((len(x), n)); da = np.empty((len(x), n, nd if 0 < nd < H else H))
    lib.clocks(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, s.kind, tw.ctypes.data, len(x), x.ctypes.data, nd, h, e.ctypes.data, a.ctypes.data, da.ctypes.data); return e, a, da
def dmc(s, x, seed, tau, eb, burn, count):
    x = f8(x).reshape(-1, H).copy(); st = np.empty((count, 5))
    lib.dmc(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, s.kind, len(x), seed, tau, eb, burn, count, x.ctypes.data, st.ctypes.data)
    return x, st
def block(e, nb=20):
    m = len(e) // nb * nb; b = e[len(e) - m:].reshape(nb, -1).mean(1); return b.mean(), b.std(ddof=1) / np.sqrt(nb)

def load(name="modes/all-26_30.npz", rs=30, kind=1):
    z = np.load(f"{PARENT}/{name}")
    return State(rs, z["base"], z["field"], z["node"], kind)
def start(m, seed): return (np.random.default_rng(seed).random((m, H)) - .5) * L
def mean_se(e):
    """mean and standard error over chains (axis 0)"""
    c = e.mean(1); return c.mean(), c.std(ddof=1) / np.sqrt(len(c))
def rhat(a):
    h = a.shape[1] // 2; b = np.concatenate([a[:, :h], a[:, h:2 * h]]); W = b.var(1, ddof=1).mean(); B = b.mean(1).var(ddof=1)
    return np.sqrt((h - 1) / h + B / W)
