"""OpenMP reduction over single-threaded BLAS products."""

import ctypes as ct
from functools import lru_cache
import numpy as np


@lru_cache
def library():
    f = ct.CDLL("./work/day/gram.so").gram
    f.argtypes = [ct.c_int] * 4 + [ct.c_void_p] * 2
    f.restype = None
    return f


def gram(g, base=None, last=None):
    g = np.ascontiguousarray(g, dtype=np.float64)
    n, f, d = g.shape
    if base is None:
        assert last is None
        last = f
        a = np.empty((f, f))
    else:
        assert base.shape == (f, f) and 0 < last <= f
        a = np.array(base, dtype=np.float64, order="C", copy=True)
    library()(n, f, d, last, g.ctypes.data, a.ctypes.data)
    return a


if __name__ == "__main__":
    from plane import out

    rng = np.random.default_rng(15730)
    e = []
    for n, f, d in [(5, 83, 128), (48, 901, 256), (64, 136, 128)]:
        x = rng.normal(size=(n, f, d))
        y = gram(x)
        e.append(abs(y - (x @ x.transpose(0, 2, 1)).sum(0)).max())
        x[:, -8:] *= 1.23
        z = gram(x, y, 8)
        e.append(abs(z - (x @ x.transpose(0, 2, 1)).sum(0)).max())
    print(e, flush=True)
    assert max(e) < 1.0e-8
    out("gramCheck", dict(maxima=e))
