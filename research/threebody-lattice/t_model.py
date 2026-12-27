import sys, time, numpy as np; from model import *
name, N, ir = sys.argv[1], int(sys.argv[2]), sys.argv[3]; c = Cell(name, N, 8, ir); print(c.name, c.R, c.E0, c.shells)
m = Model(c, [pair(c), dh(c), triple(c, "E")], bf=(1, 2)); print(m.names); rng = np.random.default_rng(1); th = m.start(); th[m.nf:] += rng.normal(size=m.n - m.nf) * .05
t = time.time(); v, T = m.wf(th, True); print("t deriv", time.time() - t); T = T - np.outer(v, v @ T); k = rng.normal(size=m.n); h = 1e-5; fd = (m.wf(th + h * k) - m.wf(th - h * k)) / 2 / h; print("deriv err", np.abs(T @ k - fd).max(), np.abs(fd).max())
# lattice symmetry of the full state: the reduced Hamiltonian only makes sense if psi(g x) = chi psi(x). Test on random states and random group elements.
from cell import lib
L = c.L
def full(u, d):
    s = m; w = Model.__new__(Model); psi = np.zeros(len(u)); f = th[:m.nf].copy(); e = th[m.nf:m.nf + m.ne].copy()
    lib.trial(ct.c_int64(len(u)), P(u), P(d), I(m.nf), P(f), P(m.cls), P(m.cs), P(m.kind), ct.c_double(m.sB), I(len(m.bf)), P(m.nnb), P(m.nb), P(e), P(psi), None); return psi
idx = rng.integers(0, c.R, 400); u, d = c.u[idx].copy(), c.d[idx].copy(); g = rng.integers(0, c.nG, 400); u2 = np.zeros_like(u); d2 = u2.copy(); sg = c.chi[g].copy()
for z in range(400):
    for (a, b) in ((u, u2), (d, d2)):
        p = [c.perm[g[z], i] for i in range(L) if a[z] >> i & 1]; b[z] = sum(1 << int(x) for x in p); sg[z] *= (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))
a, b = full(u, d), full(u2, d2); print("sym err", np.abs(a * sg - b).max() / np.abs(a).max(), "flip err", np.abs(full(d, u) - a).max() / np.abs(a).max())
