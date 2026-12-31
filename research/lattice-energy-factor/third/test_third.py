"""E, W and K of a small random state against exact imaginary time: H^k psi on all configurations of a 10-site cluster"""
import itertools, numpy as np; from collect import *; from collect import _l
_l.table4.argtypes = [I, I, ip, ip, dp, dp, ip, ip, I, ip, dp]; N = 10; r = np.random.default_rng(2); b = np.array([(i, (i + d) % N) for d in (1, 2) for i in range(N)]); f = r.normal(size=(N, N)); f = (f + f.T) / 2; c = pair.Cell(N, b, np.ones(len(b)), np.ascontiguousarray(f)); nr = second.near(c, -1)
X = np.array([[1 if i in u else -1 for i in range(N)] for u in itertools.combinations(range(N), N // 2)], np.int32); idx = {tuple(x): k for k, x in enumerate(X)}; psi = np.array([np.linalg.det(f[np.ix_(x > 0, x < 0)]) for x in X])
H = np.zeros((len(X),) * 2)      # psi has its fermion ordering sign in it: fix the relative signs with h_b from the table
o = np.empty((len(X), len(b) + 1, 5)); _l.table4(N, len(b), c.bi, c.bj, c.J, c.f, *nr, len(X), X, o); s = np.ones(len(X)); seen = {0}; todo = [0]
for k in todo:
    for l, (i, j) in enumerate(b):
        if X[k, i] != X[k, j]:
            y = X[k].copy(); y[i], y[j] = y[j], y[i]; m = idx[tuple(y)]
            if m not in seen: seen.add(m); todo.append(m); s[m] = np.sign(o[k, l, 3] * psi[k] * s[k] * psi[m])
psi = psi * s
for k, x in enumerate(X):
    for i, j in b:
        H[k, k] += x[i] * x[j] / 4
        if x[i] != x[j]: y = x.copy(); y[i], y[j] = y[j], y[i]; H[k, idx[tuple(y)]] += .5
h = [psi]
for _ in range(3): h.append(H @ h[-1])
e1, e2, e3 = (h[k] / psi for k in (1, 2, 3)); K = e3 - 3 * e1 * e2 + 2 * e1**3
for name, a, y in (("E", e1, o[:, -1, 0]), ("W", e2 - e1**2, o[:, -1, 2]), ("K", K, o[:, -1, 4])): print(name, "largest relative difference %.1e" % (abs(a - y) / (1 + abs(a))).max())
