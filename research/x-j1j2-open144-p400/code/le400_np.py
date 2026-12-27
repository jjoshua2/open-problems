import numpy as np, pair, cells, fit
L, M, b, J = cells.cell("sq-20x20-0.5"); N = L*M
f = fit.bcs(L, M)
c = pair.Cell(N, b, J, f)
x = c.start(4, 5)
x, o, a, xs = c.run(x, pair.HOST, 3, 10, 1, 1, 0, mode=0)
X = np.ascontiguousarray(xs.reshape(-1, N)[:4])
out, rr, ee = c.probe(X, pair.HOST)
def logdet_sign(conf, f):
    up = np.where(conf > 0)[0]; dn = np.where(conf < 0)[0]
    sign, ld = np.linalg.slogdet(f[np.ix_(up, dn)])
    return ld, sign
def eloc(conf):
    ld0, s0 = logdet_sign(conf, f)
    e = 0.0
    for (i, j), jj in zip(b, J):
        if conf[i] == conf[j]:
            e += jj/4
        else:
            e -= jj/4
            y = conf.copy(); y[i], y[j] = y[j], y[i]
            ld, s = logdet_sign(y, f)
            e += (jj/2) * s * s0 * np.exp(ld - ld0)
    return e
np_e = np.array([eloc(xx) for xx in X])
print("max|C++ - numpy det| ", np.abs(np_e - out[:, 2]).max(), "E/site", np_e.mean()/N, out[:, 2].mean()/N)
