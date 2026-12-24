import cell128 as c
from cell128 import *
for n, j in [(128, 0), (128, 1)]:
    m = Cell128('stripe', 32, j)
    lib = libL
    p = np.ascontiguousarray(m.p, float)
    def ev(x):
        x = np.ascontiguousarray(x.reshape(-1, 2 * n)); z = np.empty((len(x), 2 * n + 3))
        lib.fermion(2, n, 32., p.ctypes.data, m.sites.ctypes.data, 0, len(x), 0, 0, 0, .1, x.ctypes.data, z.ctypes.data, None)
        return z
    rng = np.random.default_rng(1); x = rng.permutation(m.X) + rng.normal(size=(2, n, 2)) * .3
    a = ev(x)
    for name, u in [('a1', fc.a[0]), ('2a1', 2 * fc.a[0]), ('a2', fc.a[1]), ('2a2', 2 * fc.a[1])]:
        b = ev(x + u)
        print(n, j, name, 'dlog', np.round(b[:, 0] - a[:, 0], 6), 'sign ratio', b[:, 2] * a[:, 2])
