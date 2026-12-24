"""Triangular stars, with the 64-cell piecewise-linear interpolant frozen across sizes."""

import ctypes as ct
import itertools
from functools import lru_cache

from plane import State, np
from scipy.spatial import Delaunay


@lru_cache(None)
def geometry(n, cut):
    s = State(n)
    B = np.ascontiguousarray(2 * np.pi * np.linalg.inv(s.L.T))
    U = 2 * np.pi * np.linalg.inv(s.unit.T)
    G = np.linalg.norm(U[0])
    g = np.array(list(itertools.product(range(-32, 33), repeat=2)))
    r = np.linalg.norm(g @ B, axis=1)
    mask = (r > 0) & (r < G * cut + 1.0e-8)
    g = g[mask].astype(np.int32)
    assert abs(g).max() < 32
    q = g @ B
    index = {tuple(k): i for i, k in enumerate(g)}
    terms = {"pair": [], "tri": []}
    for a, k in enumerate(g):
        if tuple(k) < (0, 0):
            continue
        angle = abs((np.arctan2(*q[a, ::-1]) + np.pi / 6) % (np.pi / 3) - np.pi / 6)
        r = np.linalg.norm(q[a])
        u = r / G * np.array([np.cos(angle), np.sin(angle)])
        terms["pair"].append(
            (tuple(np.round(u, 10)), a, index[tuple(-k)], -1, 1 / (n * r**1.5))
        )
    for v in [U[0], U[1], U.sum(0)]:
        h = np.rint(v @ np.linalg.inv(B)).astype(int)
        c = index[tuple(h)]
        assert np.linalg.norm(q[c] - v) < 1e-8
        for a, k in enumerate(g):
            b = index.get(tuple(-k - h))
            if b is None or a > b:
                continue
            t = (q[a] - q[b]) * 0.5
            u = np.abs([t @ v, t @ np.array([-v[1], v[0]])]) / G**2
            scale = (0.5 if a == b else 1.0) / n**2
            terms["tri"].append((tuple(np.round(u, 10)), a, b, c, scale))
    return B, g, q, terms


def interpolate(points, targets):
    # Retain exact grid points. Nearest extension only outside the convex hull.
    ref = {u: i for i, u in enumerate(points)}
    d = Delaunay(points)
    for u in targets:
        if u in ref:
            yield [(ref[u], 1.0)]
            continue
        i = d.find_simplex(u, tol=1.0e-9)
        if i < 0:
            yield [(np.argmin(np.linalg.norm(d.points - u, axis=1)), 1.0)]
            continue
        z = d.transform[i, :2] @ (u - d.transform[i, 2])
        yield [
            (k, v)
            for k, v in zip(d.simplices[i], [*z, 1 - z.sum()])
            if abs(v) > 1.0e-10
        ]


class Basis:
    def __init__(self, n, cut=1.3, mesh=64):
        assert n in [64, 128] and mesh in [64, 128] and 1.1 <= cut <= 1.8
        self.n = n
        self.B, self.g, self.q, terms = geometry(n, cut)
        self.names = []
        lines = []
        for kind, group in terms.items():
            points = sorted(set(u[0] for u in geometry(mesh, cut)[-1][kind]))
            j = len(self.names)
            self.names.extend([f"{kind}_{x:.10f}_{y:.10f}" for x, y in points])
            maplist = interpolate(points, [t[0] for t in group])
            for (_, a, b, c, s), row in zip(group, maplist):
                assert abs(sum(h for _, h in row) - 1) < 1.0e-7
                for k, v in row:
                    lines.append((k + j, a, b, c, s * v))
        z = np.array(sorted(lines))
        self.term = z[:, :4].astype(np.int32).copy(order="C")
        self.coef = z[:, 4].copy()
        self.lib = ct.CDLL("./work/day/density.so").density
        I, V = ct.c_int, ct.c_void_p
        self.lib.argtypes = [I, I, I, V, V, V, I, I, V, V, V, V, V]
        self.lib.restype = None

    def expand(self, w, full):
        """Lift evaluated coefficients onto the unrestricted symmetry mesh."""
        assert full.n == self.n and np.array_equal(full.g, self.g)
        value = {}
        for (j, *term), c in zip(self.term, self.coef):
            t = tuple(term)
            value[t] = value.get(t, 0.0) + w[j] * c
        v = np.full(len(full.names), np.nan)
        for (j, *term), c in zip(full.term, full.coef):
            a = value.pop(tuple(term)) / c
            if np.isfinite(v[j]):
                assert abs(v[j] - a) < 1e-10
            v[j] = a
        assert not value and np.isfinite(v).all()
        return v

    def ev(self, x, w=None):
        x = np.ascontiguousarray(x, float).reshape(-1, self.n * 2)
        if w is not None:
            w = np.ascontiguousarray(w, float)
            assert w.shape == (len(self.names),)
        y = np.empty((len(x), 1 if w is not None else len(self.names), 2 + 2 * self.n))

        def ptr(v):
            return v.ctypes.data

        self.lib(
            len(x),
            self.n,
            len(self.q),
            ptr(self.B),
            ptr(self.g),
            ptr(self.q),
            len(self.names),
            len(self.term),
            ptr(self.term),
            ptr(self.coef),
            ptr(x),
            None if w is None else ptr(w),
            ptr(y),
        )
        return y[:, 0] if w is not None else y
