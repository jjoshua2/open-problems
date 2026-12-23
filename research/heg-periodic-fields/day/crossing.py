"""Follow opposite-spin exchanges through zeros of the original and refit polarized F."""

import numpy as np
from plane import Plane, bank, data, out
from validation import nearest, raising


def test(key, old):
    d = data(key)
    s = Plane(d["n"], d["tw"], "pure", d["fit"])
    # Winding flips the second boundary sign. F is evaluated at the
    # complementary twist to obtain the same final sector as s.
    f = Plane(s.n, 1 - s.tw, "polar", old)
    x = bank("day/" + key)[0][1, -1]
    i = 0
    # A nearby opposite-spin partner avoiding any wrap in the chosen chart.
    j = s.m + np.linalg.norm(x[i] - x[s.m :], axis=1).argmin()
    a, b = x[i], x[j]
    u = (a - b) / 2
    v = np.array([-u[1], u[0]])

    def point(t):
        y = x.copy()
        w = np.cos(t * np.pi) * u + np.sin(t * np.pi) * v
        y[i] = (a + b) / 2 + w
        y[j] = (a + b) / 2 - w
        return y

    z = f.ev(np.stack([x, point(1)]))
    assert z[0, 1] == -z[1, 1] and abs(z[0, 0] - z[1, 0]) < 1.0e-7
    lo, hi = 0.0, 1.0
    for _ in range(40):
        t = (lo + hi) / 2
        if f.ev(point(t))[0, 1] == z[0, 1]:
            lo = t
        else:
            hi = t
    t = (lo + hi) / 2
    y = point(t)
    sep = nearest(s, y[:, None] - y[None, :])[0]
    r = np.linalg.norm(sep, axis=2)[np.triu_indices(s.n, 1)].min()
    assert r > 0.001
    test = np.stack([point(t - 0.0001), y, point(t + 0.0001)])

    def relative(a):
        z = a.ev(test, 1)
        return z[:, 1] * np.exp(z[:, 0] - z[[0, 2], 0].max())

    F = relative(f)
    A = relative(s)
    spin = raising(s, y)
    assert F[0] * F[2] < 0 and abs(F[1]) < 1.0e-6
    assert abs(A[1]) > 0.001 and spin < 1.0e-7
    result = dict(
        source=key,
        polarFit=old,
        initial=[1, f.tw],
        final=[1, s.tw],
        ij=[int(i), int(j)],
        t=t,
        minSep=r,
        polar=F,
        projected=A,
        raising=spin,
        logRelativeToStart=s.ev(y)[0, 0] - s.ev(x)[0, 0],
    )
    print(key, old, r, F, A, spin, flush=True)
    return result


if __name__ == "__main__":
    out(
        "released2",
        [
            test(key, old)
            for key, fit in [
                ("nextS", "nextP64"),
                ("verifyS10", "thirdP"),
                ("verifyS11", "thirdP"),
            ]
            for old in [None, fit]
        ],
    )
