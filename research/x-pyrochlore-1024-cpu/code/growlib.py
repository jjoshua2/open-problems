import itertools, numpy as np
GEOM = {
 "pyrochlore": (((0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)), ((0.125, 0.125, 0.125), (0.125, 0.375, 0.375), (0.375, 0.125, 0.375), (0.375, 0.375, 0.125))),
}
_PYRO = ((0.125, 0.125, 0.125), (0.125, 0.375, 0.375), (0.375, 0.125, 0.375), (0.375, 0.375, 0.125))
GEOM["pyrochlore-cubic"] = (((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)), tuple((f[0] + t[0], f[1] + t[1], f[2] + t[2]) for f in ((0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)) for t in _PYRO))
def grow(f, kind, small, big, sup):
    A, T = GEOM[kind]; A, T = np.array(A), np.array(T); nb = len(T); cs, cb = (list(itertools.product(*map(range, e))) for e in (small, big)); ix = {c: k for k, c in enumerate(cs)}; S, B = np.array(small), np.array(big); im = list(itertools.product((-1, 0, 1), repeat=len(small)))
    if (S % sup).any() or (B % sup).any(): raise ValueError("both cells must hold whole supercells")
    F = np.zeros((len(cb) * nb,) * 2)
    for a, ca in enumerate(cb):
        for b, c in enumerate(cb):
            d = np.array(c) - ca; i0 = np.array(ca) % sup
            for s, t in itertools.product(range(nb), repeat=2):
                L = [np.linalg.norm((d + np.array(k) * B) @ A + T[t] - T[s]) for k in im]; lo = min(L); D = [d + np.array(k) * B for k, l in zip(im, L) if l < lo + 1e-9]; v = 0.
                for e in D:
                    l = [np.linalg.norm((e + np.array(k) * S) @ A + T[t] - T[s]) for k in itertools.product((-2, -1, 0, 1, 2), repeat=len(small))]
                    if min(l) > lo - 1e-9: v += f[ix[tuple(i0 % S)] * nb + s, ix[tuple((i0 + e) % S)] * nb + t] / sum(abs(q - lo) < 1e-9 for q in l)
                F[a * nb + s, b * nb + t] = v / len(D) if len(D) == 1 else v
    return (F + F.T) / 2
