"""Two-body response on a paired state (prf.cpp). Resp(state): state is a ppf.State; feat, run and the feature layout are those of the determinant version (loc.py, fast.py in research/hubbard-response)."""
import ctypes, os, numpy as np, hubbf as H, pbf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libprf.so")); P = H.P; C, D, VP = ctypes.c_int, ctypes.c_double, ctypes.c_void_p; NT = 128
class RPar(ctypes.Structure): _fields_ = [(k, C) for k in ("ns", "nsh", "ncl")] + [(k, VP) for k in ("nbS", "shS", "ycl", "eta", "g", "b")]
class Resp:
    def __init__(s, st, tau=0.4, rmax=1):
        g = st.geo; l = g.lat; L = g.L; s.st, s.L, s.N = st, L, st.N; S = lambda a, b: H.site(g.lx, g.ly, a, b); dl = pbf.disp(g.lx, g.ly, rmax); fold = lambda u, v: tuple(abs(int(q)) for q in H.near(g.lx, g.ly, u, v))
        s.nbS = np.stack([S(l.x + u, l.y + v) for u, v in dl], 1).astype(np.int32).copy(); s.shells = sh = sorted({fold(*q) for q in dl}, key=lambda q: (sum(q), -q[0])); back = [dl.index(divmod(int(S(-u, -v)), g.ly)) for u, v in dl]; s.shS = np.array([[sh.index(fold(*q)) for q in dl], back], np.int32).copy()
        yy = l.y % g.lam; s.ycl = np.minimum(yy, g.lam - 1 - yy).astype(np.int32).copy(); s.ncl = (g.lam + 1) // 2; s.nsh = len(sh); s.eta = np.ascontiguousarray(np.sign(st.b.prof), np.float64); s.P = s.ncl * s.nsh * NT
        xy = np.stack([l.x, l.y], 1); k = H.momenta(g.lx, g.ly) + np.pi * np.array([getattr(g, "ax", 0) / g.lx, getattr(g, "ay", 0) / g.ly]); e = -2 * np.cos(k).sum(1); e -= np.sort(e)[st.N // 2 - 1]; ph = np.exp(1j * (xy @ k.T)); f = lambda v: np.ascontiguousarray(((ph * np.exp(-tau * np.maximum(0, v))) @ ph.conj().T).real / L); s.g, s.b = f(e), f(-e)
        s.p = p = RPar(); p.ns, p.nsh, p.ncl = s.nbS.shape[1], s.nsh, s.ncl
        for q in ("nbS", "shS", "ycl", "eta", "g", "b"): setattr(p, q, getattr(s, q).ctypes.data)
    def feat(s, conf, h=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); f = np.zeros((n, s.P)); fh = np.zeros((n, s.P)) if h else None; e = np.zeros(n); l = np.zeros(n); sg = np.zeros(n, np.int32); p = s.st.b.pars(); bad = lib.wfeat(ctypes.byref(p), P(s.st.F), ctypes.byref(s.p), C(n), P(conf), P(f), P(fh), P(e), P(l), P(sg)); assert not bad, bad; return f, fh, e, l, sg
    def run(s, coef, c0, conf, rng, burn=0, ns=1, thin=1, pswap=.35, pany=.05, every=100, eloc=True):
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(3); p = s.st.b.pars(); coef = np.ascontiguousarray(coef, np.float64); assert coef.size == s.P
        lib.wrun(ctypes.byref(p), P(s.st.F), ctypes.byref(s.p), P(coef), D(c0), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pswap), D(pany), C(every), P(oc), P(oe if eloc else None), P(ol), P(info)); return oc, oe, ol, info
