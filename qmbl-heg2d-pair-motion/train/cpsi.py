import ctypes as C, numpy as np, os
from model import shells, closed_shell, lift_table
from state import LAW_B, LAW_S, law_table

D = C.POINTER(C.c_double)


class Par(C.Structure):
    _fields_ = (
        [(k, C.c_int) for k in 'n nup K As Av At Mv Mt Mx H nl nG nk pair'.split()]
        + [('rs', C.c_double), ('L', C.c_double)]
        + [(k, D) for k in 'u ws wv wt P Q Pt Qt X1 X2 X3 W b uh eta cv ct G pw pwb sw swb k f0 f2 e0 e2'.split()]
        + [('nK', C.c_int), ('nm', C.c_int), ('Ks', D), ('T', D), ('mem', C.POINTER(C.c_int))]
        + [(k, C.c_int) for k in ('nb', 'nq', 'nl0', 'nl1')]
        + [('law', C.POINTER(C.c_int)), ('wl', D), ('Fl', D), ('gd', C.c_double * 2)]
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
            G=G,
            pw=np.asarray(p['pw'])[gi],
            pwb=np.asarray(p['pwb'])[gi],
            sw=np.asarray(p.get('sw', np.zeros(c.npw)))[gi],
            swb=np.asarray(p.get('swb', np.zeros(c.npw)))[gi],
            k=k,
            **{t: np.asarray(p.get(t, np.zeros(c.K))) for t in ('f0', 'f2', 'e0', 'e2')},
        )
        for key, a in A.items():
            a = np.ascontiguousarray(a, dtype=float)
            s.keep.append(a)
            setattr(q, key, a.ctypes.data_as(D))
        # lifts of two electrons as a list: spin, empty wave, occupied wave, twice
        rows, T, K = [], [], {}
        at = lambda v: K.setdefault(tuple(v), len(K))
        if 'cl' in p:
            t = lift_table(c.nup, c.n - c.nup, len(p['cl']))
            for a, k_, b, l, z in zip(t['a'], t['k'], t['b'], t['l'], t['c']):
                rows.append((0, at(t['K'][0][a]), k_, 1, at(t['K'][1][b]), l))
                T.append(2 * p['cl'][z])

        def give(key, a, kind=float):
            a = np.ascontiguousarray(a, dtype=kind)
            s.keep.append(a)
            setattr(q, key, a.ctypes.data_as(D if kind is float else C.POINTER(C.c_int)))

        q.nb, q.gd = 0, tuple(map(float, p.get('gd', (0, 1))))
        if 'cq' in p:  # the law of all lifts
            t, Q = law_table(c.nup, c.n - c.nup)
            u = 4 * np.pi / c.n
            q.nb, q.nq, q.nl0, q.nl1 = len(LAW_B), len(Q), len(t[0]['a']), len(t[1]['a'])
            give('law', [(at(w['K'][a]), k_, i, z) for w in t for a, k_, i, z in zip(w['a'], w['k'], w['q'], w['s'])], np.int32)
            give('wl', np.exp(-u * np.outer(np.concatenate([w['d'] for w in t]), LAW_B)))
            give('Fl', np.asarray(p['cq']) @ np.exp(-u * np.outer(LAW_S, (Q**2).sum(1))) * 2 / (np.pi * c.n))
        q.nK, q.nm = len(K), len(rows)
        if K:
            give('Ks', np.array(list(K)) * 2 * np.pi / c.L)
        if rows:
            give('T', T)
            give('mem', rows, np.int32)
        s.q = q

    def __call__(s, x):
        x = np.ascontiguousarray(x, dtype=float)
        la = np.empty(len(x))
        sg = np.empty(len(x))
        lib.psi(C.byref(s.q), x.ctypes.data_as(D), len(x), la.ctypes.data_as(D), sg.ctypes.data_as(D), s.nt)
        return sg, la
