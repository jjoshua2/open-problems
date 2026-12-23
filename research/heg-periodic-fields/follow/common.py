import ctypes as ct
import json
from pathlib import Path

import numpy as np
from run import State, read


def put(key, a):
    Path("follow/data/" + key + ".json").write_text(
        json.dumps(a, indent=1, allow_nan=False, default=lambda x: x.tolist()) + "\n"
    )


def get(k):
    return read("follow/data/" + k)


def old(k):
    return read("release/data/" + k)


def bank(k):
    f = np.load("work/" + k + ".npz")
    return f["x"], f["rows"]


def lib(s, path):
    f = ct.CDLL(path).batch
    f.argtypes = s.fn.argtypes
    f.restype = None
    s.fn = f


class Fields:
    def __init__(self):
        from itertools import product

        # Orbit sums under the cubic point group, with inversion duplicates removed.
        g = [
            p
            for p in product(range(-5, 6), repeat=3)
            if 0 < sum(x * x for x in p) <= 30
        ]
        ids = {p: i for i, p in enumerate(g)}
        self.q = np.array(g) * 2 * np.pi / State().L[0, 0]

        def shape(p):
            return "".join(map(str, sorted(map(abs, p), reverse=True)))

        def neg(p):
            return tuple(-x for x in p)

        terms = {}
        for a in g:
            if a < neg(a):
                continue
            terms.setdefault("pair" + shape(a), []).append((ids[a], ids[neg(a)], -1))
        for c in g:
            if c < neg(c) or shape(c) != "330":
                continue
            for a in g:
                b = tuple(-u - v for u, v in zip(a, c))
                if b not in ids or b < a:
                    continue

                # Use the sorted component triples as an orbit key to resolve
                # degenerate pair-star combinations. c is the designated Bragg leg.
                def key(a, b):
                    return tuple(
                        sorted(max((u, v, w), (-u, -v, -w)) for u, v, w in zip(a, b, c))
                    )

                label = min(key(a, b), key(b, a))
                terms.setdefault("tri" + str(label), []).append(
                    (ids[a], ids[b], ids[c])
                )
        self.names = sorted(terms)
        self.terms = np.array(
            [(j, *t) for j, k in enumerate(self.names) for t in terms[k]], np.int32
        )
        self.fn = ct.CDLL("./work/fields.so").features
        I, V = ct.c_int, ct.c_void_p
        self.fn.argtypes = [I, I, V, I, V, I, V, V, V]
        self.fn.restype = None

    def ev(self, x, w=None):
        x = np.ascontiguousarray(x, float).reshape(-1, 162)
        z = np.zeros((len(x), len(self.names) if w is None else 1, 164))
        if w is not None:
            w = np.ascontiguousarray(w, float)
            assert w.shape == (len(self.names),)
        self.fn(
            len(x),
            len(self.q),
            self.q.ctypes.data,
            len(self.terms),
            self.terms.ctypes.data,
            len(self.names),
            x.ctypes.data,
            None if w is None else w.ctypes.data,
            z.ctypes.data,
        )
        return z if w is None else z[:, 0]


class BCC(State):
    def __init__(self, fit=None, cut=False, kind="pure"):
        assert kind in ("pure", "fixed")
        super().__init__(kind=kind)
        self.p[:] = old("fits1")["p"]
        self.fields = None
        if fit:
            d = get(fit)
            self.fields = Fields()
            assert self.fields.names == d["names"]
            self.w = np.array(d["weights"])
        if cut:
            self.p[102:104] = [1.0, 8.0]
            lib(self, "./work/short.so")

    def ev(self, x, mode=0):
        z = super().ev(x, mode)
        if self.fields:
            v = self.fields.ev(x, self.w)
            z[:, 0] += v[:, 0]
            z[:, 2] += v[:, 1]
            z[:, 5:] += v[:, 2:]
        return z
