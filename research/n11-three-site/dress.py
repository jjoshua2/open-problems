import os, sys, ctypes, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'host', 'research', 'hubbard-backflow'))
import cbf, hubbf as H
from feat import spec, features
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libcbf2.so'))
P, C, D = H.P, H.C, H.D
CELLS = {'6x32': (6,32,84), '6x48': (6,48,126), '6x64': (6,64,168)}
def load(cell):
    lx, ly, nf = CELLS[cell]
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'host', 'research', 'hubbard-backflow', 'entry', cell)
    p = dict(np.load(os.path.join(d, 'state.npz'))); g = cbf.Geo(lx, ly, 8, 0, 4)
    st = cbf.State(g, 2*nf, p.pop('Phi'), p.pop('b'), U=8.0, **p)
    return st, spec(lx, ly)
def fargs(sp, lam):
    return (C(sp['nf']), C(sp['nt']), C(sp['touch'].shape[1]), P(sp['src']), P(np.ascontiguousarray(sp['term'])),
            P(sp['touch']), P(sp['touchn']), P(sp['W']), P(np.ascontiguousarray(lam, float)), P(np.ascontiguousarray(sp['stag'], float)))
def eval2(st, sp, lam, conf):
    conf = np.ascontiguousarray(conf, np.int8); n = len(conf)
    e, l, F = np.zeros(n), np.zeros(n), np.zeros(n)
    bad = lib.ceval2(ctypes.byref(st.pars()), C(n), P(conf), P(e), P(l), P(F), *fargs(sp, lam))
    return e, l, F, bad
def run2(st, sp, lam, conf, rng, burn=0, ns=1, thin=1, single=True, eloc=True):
    nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(3)
    lib.crun2(C(int(single)), ctypes.byref(st.pars()), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(0.35), D(0.05), C(4),
              P(oc), P(oe if eloc else None), P(ol), P(info), *fargs(sp, lam))
    return oc, oe, ol, info
def evalD(st, sp, lam, conf):
    conf = np.ascontiguousarray(conf, np.int8); n = len(conf)
    e, F = np.zeros(n), np.zeros(n); Dm = np.zeros((n, sp['nt']), np.float32)
    bad = lib.cevalD(ctypes.byref(st.pars()), C(n), P(conf), P(e), P(F), P(Dm), *fargs(sp, lam))
    return e, F, Dm, bad
