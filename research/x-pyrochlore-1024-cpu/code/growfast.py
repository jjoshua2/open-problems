import itertools, numpy as np
from growlib import GEOM
def grow(f, kind, small, big, sup):
    A, T = GEOM[kind]; A, T = np.array(A, float), np.array(T, float); nb = len(T)
    cs = list(itertools.product(*map(range, small))); cb = list(itertools.product(*map(range, big)))
    ix = {c: k for k, c in enumerate(cs)}
    S, B = np.array(small), np.array(big)
    imb = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    ims = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=3)))
    # basis pair offsets
    off = T[None, :, :] - T[:, None, :]   # off[s,t] = T[t]-T[s]
    F = np.zeros((len(cb) * nb,) * 2)
    for a, ca in enumerate(cb):
        i0 = np.array(ca) % sup
        for b, c in enumerate(cb):
            d = np.array(c) - ca
            disp = (d + imb * B) @ A                      # (27, 3)
            for s in range(nb):
                for t in range(nb):
                    L = np.linalg.norm(disp + off[s, t], axis=1)
                    lo = L.min(); sel = np.nonzero(L < lo + 1e-9)[0]
                    v = 0.0
                    for q in sel:
                        e = d + imb[q] * B
                        ls = np.linalg.norm((e + ims * S) @ A + off[s, t], axis=1)
                        if ls.min() > lo - 1e-9:
                            src = ix[tuple(i0 % S)] * nb + s
                            dst = ix[tuple((i0 + e) % S)] * nb + t
                            v += f[src, dst] / np.sum(np.abs(ls - lo) < 1e-9)
                    F[a * nb + s, b * nb + t] = v / len(sel) if len(sel) == 1 else v
    return (F + F.T) / 2
