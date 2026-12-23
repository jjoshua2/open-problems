"""Crystalline acoustic fields from sideband coherences. Coordinates are scaled by rs."""

import ctypes as ct
import itertools
import numpy as np
from plane import State, out


class Elastic:
    def __init__(self, n, anis=False):
        s = State(n)
        assert n in (64, 128)
        self.n = n
        self.inv = np.linalg.inv(s.L)
        B = 2 * np.pi * self.inv.T
        U = 2 * np.pi * np.linalg.inv(s.unit.T)
        G = np.linalg.norm(U[0])
        M = U[0] / G
        H = np.rint(U @ np.linalg.inv(B)).astype(int)
        h = np.vstack([H, H.sum(0), -H, -H.sum(0)])
        gh = h @ B
        np.testing.assert_allclose(np.linalg.norm(gh, axis=1), G)
        grid = np.array(
            [p for p in itertools.product(range(-16, 17), repeat=2) if p > (0, 0)]
        )
        k = grid[np.linalg.norm(grid @ B, axis=1) < 0.5 * G + 1.0e-8]
        self.ids = np.ascontiguousarray(
            [np.vstack((p, np.stack([p + h, -h], 1).reshape(-1, 2))) for p in k],
            np.int32,
        )
        assert abs(self.ids).max() <= 32
        self.q = np.ascontiguousarray(self.ids @ B)
        self.G = G
        self.scale = []
        self.names = []
        self.offset = [0]
        ids = []
        weights = []
        knots = np.arange(1, 5) / 8
        pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2), (3, 3)]
        for j, Q in enumerate(self.q[:, 0]):
            r = np.linalg.norm(Q)
            e = Q / r
            v = np.array([-e[1], e[0]])
            self.scale.append(
                np.c_[
                    np.ones(6) / (6 * n),
                    gh @ e / (3 * G**2 * n),
                    gh @ v / (3 * G**2 * n),
                ]
            )
            t = np.clip(r / G, knots.min(), knots.max())
            for m, angle in enumerate(
                [1.0, 2 * (M @ e) ** 2 - 1, 2 * (M @ e) * (M @ v)]
            ):
                if m and not anis:
                    continue
                for a, b in pairs if m < 2 else [(0, 3), (1, 3), (2, 3)]:
                    for l, d in enumerate(knots):
                        w = max(0.0, 1 - 8 * abs(t - d))
                        if w < 1.0e-8:
                            continue
                        name = "DCLT"[a] + "DCLT"[b] + "_" + str(m) + "_" + str(l)
                        if name not in self.names:
                            self.names.append(name)
                        ids.append([a, b, self.names.index(name)])
                        weights.append(w * angle / n)
            self.offset.append(len(ids))
        self.scale = np.ascontiguousarray(self.scale)
        self.offset = np.ascontiguousarray(self.offset, np.int32)
        self.index = np.array(ids, np.int32)
        self.weight = np.array(weights)
        self.fn = ct.CDLL("./work/day/elastic.so").elastic
        self.fn.argtypes = [ct.c_int] * 4 + [ct.c_void_p] * 9
        self.fn.restype = None

    def ev(self, x, w=None):
        x = np.ascontiguousarray(x.reshape(-1, 2) @ self.inv).reshape(-1, self.n, 2)
        nf = len(self.names)
        if w is not None:
            w = np.ascontiguousarray(w, dtype=np.float64)
            assert w.shape == (nf,)
        y = np.empty((len(x), nf if w is None else 1, 2 + 2 * self.n))
        args = [
            self.ids,
            self.q,
            self.scale,
            self.offset,
            self.index,
            self.weight,
            x,
            w,
            y,
        ]
        self.fn(
            len(x),
            self.n,
            len(self.q),
            nf,
            *[None if z is None else z.ctypes.data for z in args],
        )
        return y if w is None else y[:, 0]

    def fields(self, x):
        z = np.exp(1j * (self.q @ x.T)).sum(2)
        return np.c_[
            z[:, 0], np.einsum("ij,ijk->ik", z[:, 1::2] * z[:, 2::2], self.scale)
        ]


def check(n):
    s = State(n)
    r = np.random.default_rng(n + 5401)
    u = Elastic(n, True)
    w = r.normal(size=len(u.names)) * 0.1
    x = s.site + r.normal(size=s.site.shape) * 0.32
    v = u.ev(x)[0]
    f = u.ev(x, w)[0]
    z = u.fields(x)
    brute = 0
    for j, (a, b, h) in enumerate(u.index):
        k = np.searchsorted(u.offset, j, side="right") - 1
        brute += w[h] * u.weight[j] * (z[k, a] * z[k, b].conjugate()).real
    y = x.copy()
    y[0] += s.L[0] - s.L[1]

    def fd(h):
        delta = np.eye(x.size).reshape(-1, n, 2) * h
        g = (u.ev(x + delta, w) - u.ev(x - delta, w)) / (2 * h)
        return np.r_[g[:, 0], g[:, 2:].trace()]

    # A frozen transverse mode on a perfect lattice has no linear charge response.
    q = u.q[0, 0]
    e = np.array([-q[1], q[0]]) / np.linalg.norm(q)

    def response(t):
        return u.fields(s.site + t * np.cos(s.site @ q)[:, None] * e)[0]

    acoustic = (response(0.00001) - response(-0.00001)) / (0.00001 * n)
    tests = dict(
        n=n,
        nq=len(u.q),
        fields=len(w),
        value=abs(f[0] - brute),
        wrap=abs(f - u.ev(y, w)[0]).max(),
        shift=abs(f - u.ev(x + [0.63, 0.12], w)[0]).max(),
        analytic=abs(acoustic - [0, 0, 0, 1j]).max(),
        direct=abs(f - w @ v).max(),
        fd=abs(np.r_[f[2:], f[1]] - (4 * fd(0.00002) - fd(0.00004)) / 3).max(),
    )
    print(tests, flush=True)
    assert max(list(tests.values())[3:]) < 2.0e-6
    return tests


if __name__ == "__main__":
    out("elasticChecks", {str(n): check(n) for n in [64, 128]})
