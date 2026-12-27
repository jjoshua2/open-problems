"""E_L and W of pair state times spin Jastrow. Bond ratios come from the C++ probe."""
import numpy as np, pair, jastrow

def eloc_from_probe(c, conf, rr_row, V, v):
    e = 0.0
    hs = []
    neigh = []
    for bi, (i, j) in enumerate(zip(c.bi, c.bj)):
        i = int(i); j = int(j)
        if conf[i] == conf[j]:
            e += c.J[bi] / 4
            continue
        e -= c.J[bi] / 4
        r = rr_row[bi, 0] * np.exp(jastrow.delta_logj(conf, i, j, V, v))
        h = 0.5 * c.J[bi] * r
        e += h
        y = conf.copy(); y[i], y[j] = y[j], y[i]
        hs.append(h); neigh.append(y)
    return e, hs, neigh

def table(c, X, V, v):
    X = np.ascontiguousarray(X, np.int32)
    out, rr, ee = c.probe(X, pair.HOST)
    EL = np.empty(len(X)); W = np.empty(len(X))
    for n, conf in enumerate(X):
        e, hs, neigh = eloc_from_probe(c, conf, rr[n], V, v)
        EL[n] = e
        if not neigh:
            W[n] = 0; continue
        Y = np.ascontiguousarray(neigh, np.int32)
        out2, rr2, ee2 = c.probe(Y, pair.HOST)
        w = 0.0
        for h, y, row in zip(hs, neigh, rr2):
            ey, _, _ = eloc_from_probe(c, y, row, V, v)
            w += h * (ey - e)
        W[n] = w
    return EL, W
