"""Order and pairing in cbf states: samples, spin exchange, bond energies, one-body and pair density matrices (obs.cpp)."""
import ctypes, os, numpy as np, hubbf as H, cbf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libobs.so")); P = H.P; C = ctypes.c_int; by = ctypes.byref
def flip(st, x, pairs): p = st.pars(); q = np.ascontiguousarray(pairs, np.int32); o = np.empty((len(x), len(q)), np.float32); assert not lib.oflip(by(p), C(len(x)), P(x), C(len(q)), P(q), P(o)); return o
def bond(st, x): p = st.pars(); o = np.empty((len(x), st.geo.L, 2), np.float32); assert not lib.obond(by(p), C(len(x)), P(x), P(o)); return o
def green(st, x, pairs): p = st.pars(); q = np.ascontiguousarray(pairs, np.int32); o = np.empty((len(x), len(q), 2), np.float32); assert not lib.ogreen(by(p), C(len(x)), P(x), C(len(q)), P(q), P(o)); return o
def pair(st, x, rng, nref, mask):
    p = st.pars(); m = np.ascontiguousarray(mask, np.int8); i = np.empty((len(x), nref, 3), np.int32); o = np.empty((len(x), nref, 4), np.float32); assert not lib.opair(by(p), C(len(x)), P(x), P(rng), C(nref), P(m), P(i), P(o)); return i, o
def sample(st, nc, ns, thin, burn, seed, x=None, eloc=True):
    """configurations (ns, nc, L) and local energies per site from fresh chains, or from x when given"""
    x = H.random_conf(st.geo.lat, nc, st.N // 2, st.N // 2, seed) if x is None else x[np.arange(nc) % len(x)].copy(); r = H.seeds(nc, seed); st.run(x, r, burn=burn, eloc=False); oc, oe, _, info = st.run(x, r, ns=ns, thin=thin, eloc=eloc); return oc, oe / st.geo.L, x, r
