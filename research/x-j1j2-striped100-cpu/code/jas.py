import ctypes, os, numpy as np
from numpy.ctypeslib import ndpointer as nd
_l = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libjas.so"))
I = ctypes.c_int; ip = nd(np.int32, flags="C"); dp = nd(float, flags="C")
_l.setup.argtypes = [I, I, ip, ip, dp, I]; _l.setv.argtypes = [dp]
_l.evaluate.argtypes = [I, ip, I, dp, dp]
_l.sample.argtypes = [I, ip, ctypes.c_long, I, I, I, I, dp, ip, dp, dp, dp, dp]

def square(L, J2):
    ix = lambda x, y: (x % L) * L + y % L
    b, J = [], []
    for x in range(L):
        for y in range(L):
            for dx, dy in ((1, 0), (0, 1)): b.append((ix(x, y), ix(x + dx, y + dy))); J.append(1.)
            for dx, dy in ((1, 1), (1, -1)): b.append((ix(x, y), ix(x + dx, y + dy))); J.append(J2)
    return np.array(b, np.int32), np.array(J)

class Jas:
    def __init__(s, L, J2, orient=0):
        s.L = L; s.N = L * L; s.b, s.J = square(L, J2); s.orient = orient
        _l.setup(s.N, len(s.J), s.b[:, 0].copy(), s.b[:, 1].copy(), s.J, orient)
    def setv(s, V): s.V = np.ascontiguousarray(V, float); _l.setv(s.V)
    def evaluate(s, X, want2=True):
        X = np.ascontiguousarray(X, np.int32).reshape(-1, s.N); o = np.empty((len(X), 4)); r = np.empty((len(X), len(s.J)))
        _l.evaluate(len(X), X, int(want2), o, r); return o, r
    def start(s, C, seed):
        r = np.random.default_rng(seed); return np.array([r.permutation(np.repeat([1, -1], s.N // 2)) for _ in range(C)], np.int32)
    def sample(s, x, seed, burn, count, thin=2, mode=0, tw=(0, 0, 0, 0)):
        x = np.ascontiguousarray(x, np.int32); C = len(x); Xf = np.empty_like(x); xs = np.empty((C, count, s.N)); o = np.empty((C, count, 4)); f = np.empty((C, count)); a = np.empty(C)
        _l.sample(C, x, seed, burn, count, thin, mode, np.array(tw, float), Xf, xs, o, f, a); return Xf, xs.astype(np.int32), o, f, a
