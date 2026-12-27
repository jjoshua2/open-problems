"""Host energy of pair state times spin Jastrow, using C++ bond ratios of the determinant."""
import numpy as np, pair, cells, jastrow

def host_eloc(c, X, V, v):
    out, rr, ee = c.probe(np.ascontiguousarray(X, np.int32), pair.HOST)
    E = np.empty(len(X))
    for n, conf in enumerate(X):
        e = 0.0
        for bi, (i, j) in enumerate(zip(c.bi, c.bj)):
            if conf[i] == conf[j]:
                e += c.J[bi] / 4
            else:
                e -= c.J[bi] / 4
                dj = jastrow.delta_logj(conf, int(i), int(j), V, v)
                e += 0.5 * c.J[bi] * rr[n, bi, 0] * np.exp(dj)
        E[n] = e
    return E, out
