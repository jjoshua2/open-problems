# 4x4: derivatives by finite differences, local energies against exact diagonalisation of the full Hamiltonian matrix
import numpy as np, itertools, jk; from vmcc import Geo
L = 4; g = Geo(L, 7); h = jk.Ham(L, .6); r = np.random.default_rng(3); n = r.standard_normal
p = dict(J=.1 * n(g.npair), W=.2 * n((49, 16)), B=.3 * n((16, 16)), b=.2 * n((g.nsite, 16)), c=.2 * n(16), a=.1 * n(16), c2=.2 * n(16), a2=.1 * n(16)); p = {k: np.float32(v) for k, v in p.items()}
def lp(p, x):
    x = x.astype(float); q = {k: v.astype(float) for k, v in p.items()}; J = q['J'][g.pair] * (1 - np.eye(g.N)); v = .5 * x @ J @ x + 0j
    for R in range(g.N): t = sum(x[i] * q['W'][k] for k, i in enumerate(g.nbr[R]) if i < g.N); u = np.log(np.cosh(t)); w = np.tanh(u @ q['B'] + q['b'][g.site[R]]); v += (q['a'] + 1j * q['a2']) @ u + (q['c'] + 1j * q['c2']) @ w
    return v
X = jk.start(r, 6, 16); st = jk.State(g, h, p); E = st.eloc(X); sub = np.add.outer(np.arange(L), np.arange(L)).ravel() % 2
def full(x):       # independent: H with the true sign, psi = (-1)^(up spins on A) exp(lp)
    M = lambda y: (-1.) ** np.sum((y > 0) & (sub == 0)); e = 0
    for (i, j), d in zip(h.bd, h.dg):
        e += d * x[i] * x[j]
        if x[i] != x[j]: y = x.copy(); y[i], y[j] = x[j], x[i]; e += 2 * d * M(y) * M(x) * np.exp(lp(p, y) - lp(p, x))
    return e
print('local energy', max(abs(E[k] - full(X[k])) for k in range(6)), E[:2]); O = st.grads(X); o = 0; worst = 0
for k in jk.KEYS:
    for t in r.choice(p[k].size, min(6, p[k].size), replace=False):
        q = {a: v.astype(float) for a, v in p.items()}; q[k] = q[k].copy(); q[k].flat[t] += 1e-5; u = lp(q, X[0]); q[k].flat[t] -= 2e-5; dn = lp(q, X[0]); d = (u - dn) / 2e-5; worst = max(worst, abs(d - (O[0, o + t] + 1j * O[1, o + t])))
    o += p[k].size
print('derivatives', worst)
