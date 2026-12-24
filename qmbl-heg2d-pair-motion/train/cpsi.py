import ctypes as C, numpy as np, os
from model import shells, closed_shell

D = C.POINTER(C.c_double)


class Par(C.Structure):
    _fields_ = (
        [(k, C.c_int) for k in 'n nup K As Av At Mv Mt Mx H nl nG nk pair'.split()]
        + [('rs', C.c_double), ('L', C.c_double)]
        + [(k, D) for k in 'u ws wv wt P Q Pt Qt X1 X2 X3 W b uh eta cv ct G pw pwb k f0 f2 e0 e2'.split()]
    )


lib = C.CDLL(os.path.dirname(os.path.abspath(__file__)) + '/libpsi.so')
lib.psi.argtypes = [C.POINTER(Par), D, C.c_long, D, D, C.c_int]


class Psi:
    def __init__(s, c, p, nt=4):
        s.nt = nt
        s.keep = []
        q = Par(c.n, c.nup, c.K, c.As, c.Av, c.At, c.Mv, c.Mt, c.Mx, c.H, c.layers, 0, 0, int('f0' in p), c.rs, c.L)
        G, gi = shells(c.L, c.npw)
        k = closed_shell(c.nup, c.L)
        q.nG = len(G)
        q.nk = len(k)
        nin = c.As + c.Mv + c.Mt + c.Mx + c.H

        def st(key):
            a = [np.asarray(p[key if (key == 'u' and l == 0) else f'{key}{l}'], float) for l in range(c.layers)]
            if key == 'W':
                a = [np.concatenate([w, np.zeros((c.H, nin - w.shape[1]))], 1) for w in a]
            return np.stack(a)

        A = {key: st(key) for key in 'u ws wv wt P Q Pt Qt X1 X2 X3 W b uh eta cv ct'.split()}
        A.update(
            G=G, pw=np.asarray(p['pw'])[gi], pwb=np.asarray(p['pwb'])[gi], k=k, **{t: np.asarray(p.get(t, np.zeros(c.K))) for t in ('f0', 'f2', 'e0', 'e2')}
        )
        for key, a in A.items():
            a = np.ascontiguousarray(a, dtype=float)
            s.keep.append(a)
            setattr(q, key, a.ctypes.data_as(D))
        s.q = q

    def __call__(s, x):
        x = np.ascontiguousarray(x, dtype=float)
        la = np.empty(len(x))
        sg = np.empty(len(x))
        lib.psi(C.byref(s.q), x.ctypes.data_as(D), len(x), la.ctypes.data_as(D), sg.ctypes.data_as(D), s.nt)
        return sg, la
