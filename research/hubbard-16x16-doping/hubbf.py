"""Python side of the backflow engine (hubbf.cpp): lattices, states, sampling, minSR/SPRING training."""
import ctypes, os, numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); lib = ctypes.CDLL(os.path.join(_h, "libhubbf.so"))
P = lambda a: None if a is None else a.ctypes.data_as(ctypes.c_void_p)
D, C = ctypes.c_double, ctypes.c_int

SKEW = {(12, 24): 12}      # tilted square of 288 sites, edge vectors (12, 12) and (-12, 12): the 12 x 24 torus whose x edge is joined with a shift of 12 along y. In these files 12 x 24 always means this cell
def site(lx, ly, a, b): return (a % lx) * ly + (b + SKEW.get((lx, ly), 0) * (a // lx)) % ly
def images(lx, ly, a, b):
    """all shortest images (n, dx, dy) of the displacement (a, b), n = 9 candidates with infinity for the longer ones; (weight, dx, dy)"""
    s = SKEW.get((lx, ly), 0); a, b = np.divmod(site(lx, ly, np.asarray(a), np.asarray(b)), ly); c = np.array([(p * lx, r * ly - p * s) for p in (-1, 0, 1) for r in (-1, 0, 1, 2)]); dx = a[None] + c[:, 0].reshape((-1,) + (1,) * a.ndim); dy = b[None] + c[:, 1].reshape((-1,) + (1,) * a.ndim)
    r = dx ** 2 + dy ** 2; w = (r == r.min(0)) * 1.0; return w / w.sum(0), dx, dy
def near(lx, ly, a, b):
    """shortest image of the displacement (a, b); on a plain torus -l/2 <= d < l/2, on a tilted one the first of equal ones"""
    if (lx, ly) not in SKEW: return (np.asarray(a) + lx // 2) % lx - lx // 2, (np.asarray(b) + ly // 2) % ly - ly // 2
    w, dx, dy = images(lx, ly, a, b); k = np.argmax(w > 0, 0)[None]; return np.take_along_axis(dx, k, 0)[0], np.take_along_axis(dy, k, 0)[0]
def offsets(lat): return near(lat.lx, lat.ly, lat.x[None] - lat.x[:, None], lat.y[None] - lat.y[:, None])      # (dx, dy)[i, j], from i to j
def momenta(lx, ly):
    """wave vectors (L, 2) of the cell"""
    m, n = np.divmod(np.arange(lx * ly), ly); return 2 * np.pi * np.stack([m / lx - n * SKEW.get((lx, ly), 0) / (lx * ly), n / ly], 1)

class Lattice:
    """lx x ly torus, site = x * ly + y (NetKet order). Neighbours: +y, -y, +x, -x; K = 8 adds the diagonals."""
    def __init__(s, lx, ly, K=4):
        s.lx, s.ly, s.L, s.K = lx, ly, lx * ly, K; s.E = 4 + 8 * K
        x, y = np.divmod(np.arange(s.L), ly); S = lambda a, b: site(lx, ly, a, b); s.x, s.y = x, y
        s.nn = np.stack([S(x, y + 1), S(x, y - 1), S(x + 1, y), S(x - 1, y)], 1).astype(np.int32).copy()
        d = [S(x + 1, y + 1), S(x + 1, y - 1), S(x - 1, y + 1), S(x - 1, y - 1)]
        s.nb = np.concatenate([s.nn, np.stack(d, 1).astype(np.int32)], 1)[:, :K].copy()
        s.sitee = np.concatenate([np.repeat(np.arange(s.L)[:, None], 4, 1)] + [np.repeat(s.nb[:, d:d + 1], 8, 1) for d in range(K)], 1)  # (L, E): orbital site of each vector

class State:
    """W[2, L, E, N] tensors and the three pair factors w, u, v (L x L, symmetric)."""
    def __init__(s, lat, W, w, u, v=None, U=8.0, N=None):
        s.lat, s.U = lat, U; s.W = np.ascontiguousarray(W, np.float64); s.N = s.W.shape[-1]; z = np.zeros((lat.L, lat.L))
        s.w, s.u, s.v = [np.ascontiguousarray(z if a is None else a, np.float64) for a in (w, u, v)]; s._f = None
    def _a(s, single):
        if single and s._f is None: s._f = s.W.astype(np.float32)
        l = s.lat; return (C(l.L), C(s.N), C(l.K), P(l.nn), P(l.nb), D(s.U), P(s._f if single else s.W), P(s.w), P(s.u), P(s.v))
    def evaluate(s, conf, single=False, eloc=True, G=False):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32)
        g = np.empty((n, s.N, s.N), np.float32) if G else None
        bad = (lib.eval_f if single else lib.eval_d)(*s._a(single), C(n), P(conf), P(e), P(l), P(sg), P(g)); return (e, l, sg, g, bad)
    def run(s, conf, rng, seeded=True, burn=0, ns=1, thin=1, pnn=0.35, pany=0.10, every=2, single=False, eloc=True):
        conf[...] = conf; nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan) if eloc else None; ol = np.full((ns, nc), np.nan); info = np.zeros(3)
        (lib.run_f if single else lib.run_d)(*s._a(single), C(nc), P(conf), P(rng), C(int(seeded)), C(burn), C(ns), C(thin), D(pnn), D(pany), C(every), P(oc), P(oe), P(ol), P(info))
        return oc, oe, ol, info

def coef_from_back(lat, back_site, b4):
    """VarBench / PR #30 backflow (b1, b2, b3 per site and neighbour, b4 per site) as the coefficient table c[2, L, E]."""
    L = lat.L; c = np.zeros((2, L, lat.E)); c[:, :, :4] = 1
    for t, sgn, a1 in ((0, 1.0, 0), (1, -1.0, 3)):      # a1: empty for up rows, doublon for hole rows
        c[t, :, 3] = b4
        for d in range(4):
            b1, b2, b3 = back_site[:, d].T
            c[t, :, 4 + 8 * d + 4 + a1] = sgn * b1; c[t, :, 4 + 8 * d + 4 + 2] = sgn * b3      # own = doublon / empty
            c[t, :, 4 + 8 * d + 2] = sgn * b2; c[t, :, 4 + 8 * d + a1] = sgn * b3              # own = singly up
    return c

def tensor(lat, Z, c):
    N = Z.shape[1]; return c[..., None] * Z.reshape(2, lat.L, N)[:, lat.sitee]

def random_conf(lat, nc, nup, ndn, seed):
    r = np.random.default_rng(seed); c = np.zeros((nc, lat.L), np.int8)
    for k in range(nc): c[k, r.permutation(lat.L)[:nup]] += 1; c[k, r.permutation(lat.L)[:ndn]] += 2
    return c

def seeds(nc, seed): r = np.random.default_rng([seed, 77]); return r.integers(0, 2**63, (nc, 4)).astype(np.uint64)

def load_6x48(path):
    d = np.load(path); lat = Lattice(6, 48)
    nb = d["nb"]; Z = d["z"]; L = 288
    if "back_site" in d.files: bs, b4 = d["back_site"], d["b4_site"]
    else: b = d["back"]; bs = np.broadcast_to(b[d["shell"], :3][None], (L, 4, 3)); b4 = np.full(L, b[0, 3])
    bs2 = np.empty((L, 4, 3)); m = (lat.nn[:, :, None] == nb[:, None, :]); assert (m.sum(2) == 1).all()
    for i in range(L):
        for k in range(4): bs2[i, k] = bs[i, np.where(m[i, k])[0][0]]
    return lat, Z, coef_from_back(lat, bs2, b4), d["w"], d["u"]

def blockerr(oe):
    """oe (ns, nc): mean and error from the spread of chain means and from the variance."""
    m = oe.mean(0); return oe.mean(), m.std(ddof=1) / np.sqrt(len(m)), oe.std() / np.sqrt(oe.size)
