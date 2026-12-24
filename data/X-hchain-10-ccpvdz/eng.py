import numpy as np, ctypes, os
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libeng.so'))
P = lambda a: ctypes.c_void_p(a.ctypes.data)
class Eng:
    def __init__(s, f):
        z = np.load(f) if isinstance(f, str) else f; s.n, s.N = int(z['n']), int(z['N'])
        m, d, h, V, y = [np.ascontiguousarray(z[k]) for k in ('meta', 'data', 'h', 'eri', 'sym')]
        lib.eng_init(s.n, s.N, ctypes.c_double(float(z['e0'])), P(h), P(V), P(y), len(m), P(m), P(d), ctypes.c_int64(len(d))); s.h, s.V, s.e0 = h, V, float(z['e0'])
    def run(s, x, energy=True):
        x = np.ascontiguousarray(x, np.int8); M = len(x); la, sg, e = np.empty(M), np.empty(M), np.empty(M)
        lib.eng_run(P(x), ctypes.c_int64(M), P(la), P(sg), P(e) if energy else None); return la, sg, e
