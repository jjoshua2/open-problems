"""Two-body response on a conditioned propagator state (rbf.cpp): psi = psi0 (c0 + c . f). Labels tie the raw features: iso (x and y bonds alike), pos (place in the stripe)."""
import ctypes, os, numpy as np, hubbf as H, cbf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "librbf.so")); P = H.P; C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p
NC = dict(oo=7, zz=7, xx=7, yy=7, ox=10, oz=6, n=10, x=10, z=6, hop=16, hi=16, hj=16, ph=10); O = np.r_[0, np.cumsum(list(NC.values()))]; NM = list(NC); D9 = NM[:9]; NT = 128
class RPars(ctypes.Structure): _fields_ = [(k, VP) for k in ("g", "bPhi", "eta")] + [(k, C) for k in ("ns", "ncl", "nsh")] + [(k, VP) for k in ("nbS", "shS", "bk", "ycl", "dxy")] + [("ly", C), ("soft", D)]
def filters(g, t2, N, tau):
    """imaginary-time filters of the free band: g damps empty levels, b filled ones. H = -sum t c+c - t2 (diagonal)"""
    l = g.lat; xy = np.stack([l.x, l.y], 1); k = xy * 2 * np.pi / np.array([g.lx, g.ly]); e = -2 * np.cos(k).sum(1) - 4 * t2 * np.cos(k).prod(1); o = np.sort(e); e = e - (o[N // 2 - 1] + o[N // 2]) / 2; ph = np.exp(1j * (xy @ k.T)); f = lambda v: ((ph * np.exp(-tau * np.maximum(0, v))) @ ph.conj().T).real / g.L; return f(e), f(-e)
class Resp:
    def __init__(s, st, tau=0.4, diag=False, soft=0.0):
        g = st.geo; L = g.L; l = g.lat; s.st, s.tau = st, tau; dl = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)] + ([(1, 1), (-1, -1), (1, -1), (-1, 1)] if diag else []); s.nbS = np.stack([(l.x + a) % g.lx * g.ly + (l.y + b) % g.ly for a, b in dl], 1).astype(np.int32).copy(); sh = {(0, 0): 0, (1, 0): 1, (0, 1): 2, (1, 1): 3}
        s.shS = np.array([sh[abs(a), abs(b)] for a, b in dl], np.int32); s.bk = np.array([dl.index((-a, -b)) for a, b in dl], np.int32); yy = l.y % g.lam; s.ycl = np.minimum(yy, g.lam - 1 - yy).astype(np.int32).copy(); s.ncl, s.nsh = (g.lam + 1) // 2, 4 if diag else 3; a, b = filters(g, st.t2, st.N, tau)
        s.g = np.ascontiguousarray(np.kron(np.eye(2), a)); s.b = np.kron(np.eye(2), b); s.bPhi = np.ascontiguousarray(s.b @ st.Phi); s.eta = np.ascontiguousarray(st.prof, np.float64); q = s.q = RPars(); q.ns, q.ncl, q.nsh = len(dl), s.ncl, s.nsh; s.P = s.ncl * s.nsh * NT
        s.dxy = np.array(dl, np.int32); q.ly, q.soft = g.ly, soft
        for k in ("g", "bPhi", "eta", "nbS", "shS", "bk", "ycl", "dxy"): setattr(q, k, getattr(s, k).ctypes.data)
    def labels(s, ch=NM, pos=(), iso=True, shells=(0, 1, 2, 3)):
        """class of every raw feature (-1: unused) and the number of classes"""
        lab = -np.ones((s.ncl, s.nsh, NT), np.int32); n = 0; seen = {}
        for y in range(s.ncl):
            for h in range(s.nsh):
                if h not in shells: continue
                for c in ch:
                    i = NM.index(c)
                    if h == 0 and i > 8 or h == 1 and iso is None: continue
                    q = (1 if iso and h == 2 else h, c, y if pos is True or c in pos else 0)
                    if q not in seen: seen[q] = n; n += NC[c]
                    lab[y, h, O[i]:O[i + 1]] = seen[q] + np.arange(NC[c])
        return np.ascontiguousarray(lab.ravel()), n
    def feat(s, conf, lab, K):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); f = np.zeros((n, K), np.float32); h = f.copy(); e, l = np.zeros(n), np.zeros(n); p = s.st.pars(); lab = np.ascontiguousarray(lab, np.int32); bad = lib.rfeat(ctypes.byref(p), ctypes.byref(s.q), C(n), P(conf), C(K), P(lab), P(f), P(h), P(e), P(l)); return f, h, e, l, bad
    def run(s, coef, c0, conf, rng, burn=0, ns=1, thin=1, pswap=0.35, pany=0.05, every=4, single=False, eloc=True):
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(4); p = s.st.pars(); coef = np.ascontiguousarray(coef, np.float64); assert coef.size == s.P
        lib.rrun(C(int(single)), ctypes.byref(p), ctypes.byref(s.q), P(coef), D(c0), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pswap), D(pany), C(every), P(oc), P(oe if eloc else None), P(ol), P(info)); return oc, oe, ol, info
def run32(R, coef, c0, conf, rng, ns=1, thin=1, every=8, chains32=False):
    """chains in double precision (chains32: single), local energies in single, again in double where they stand out"""
    oc, _, ol, info = R.run(coef, c0, conf, rng, ns=ns, thin=thin, every=4 if chains32 else every, eloc=False, single=chains32); q = oc.reshape(-1, oc.shape[2]); one = lambda x, single: R.run(coef, c0, np.ascontiguousarray(x).copy(), H.seeds(len(x), 1), ns=1, thin=0, single=single)[1][0]
    e = one(q, True); m = np.median(e); far = np.flatnonzero(~(abs(e - m) < 5 * 1.4826 * np.median(abs(e - m)))); R.far = (len(far), 0.0)
    if len(far): x = one(q[far], False); R.far = (len(far), np.nanmax(abs(x - e[far]))); e[far] = x
    return oc, e.reshape(oc.shape[:2]), ol, info
def grad(R, coef, c0, conf, cls, lab, K):
    """derivatives of log|psi| for the numbers of psi0 (classes of cbf.py), for the coefficients (class sums), for a shift of every t_i, and log|psi|"""
    st = R.st; conf = np.ascontiguousarray(conf, np.int8); n = len(conf); nP = cls["n"]; O_ = np.zeros((n, nP), np.float32); F = np.zeros((n, K), np.float32); a, l = np.zeros(n), np.zeros(n); p = st.pars(); coef = np.ascontiguousarray(coef, np.float64); R.sg = np.zeros(n, np.int32); lab = np.ascontiguousarray(lab, np.int32); b = np.ascontiguousarray(R.b)
    bad = lib.rgrad(ctypes.byref(p), ctypes.byref(R.q), P(b), P(coef), D(c0), C(n), P(conf), P(l), P(a), P(R.sg), C(nP), *[P(cls[k]) for k in ("b", "f0", "fm", "hop", "kap", "ja", "O", "gO", "J")], P(O_), C(K), P(lab), P(F)); return O_, F, a, l, bad
def expand(c, lab): return np.where(lab >= 0, np.append(c, 0.0)[lab], 0.0)
def load(path, diag=None):
    """a state with its response: state, Resp, coefficients, constant, file"""
    st, d = cbf.load(path); return st, Resp(st, float(d["tau"]), bool(d["diag"]), float(d.get("soft", 0.0))), np.array(d["coef"]), float(d["c0"]), d
def store(path, R, c, c0, **k): R.st.save(path, coef=c, c0=c0, tau=R.tau, diag=len(R.bk) > 5, soft=R.q.soft, **k)
