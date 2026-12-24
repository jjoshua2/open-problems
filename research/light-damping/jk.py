#!/usr/bin/env python3
"""Open L x L J1-J2 model with a filter-Jastrow state and a learned phase on the Marshall sign rule (kernels in jk.cpp), for comparing optimiser settings.
python jk.py L J2 OUT [--init START.npz] --diag 1e-3 --steps 100 --eval 20. The same --seed and --init give the same first samples."""
import argparse, ctypes, os, time, sys
if '--threads' in sys.argv: os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = sys.argv[sys.argv.index('--threads') + 1]
import numpy as np, scipy.linalg as sla
from vmcc import Geo
here = os.path.dirname(os.path.abspath(__file__)); lib = ctypes.CDLL(here + '/jkern.so'); ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p); KEYS = ('J', 'W', 'B', 'b', 'c', 'a', 'c2', 'a2')
class Ham:      # spin-1/2 S.S units; the sign of the sublattice rotation is in od
    def __init__(s, L, J2):
        bd, J = [], []
        for x in range(L):
            for y in range(L):
                for dx, dy, j in ((1, 0, 1.), (0, 1, 1.), (1, 1, J2), (1, -1, J2)):
                    if 0 <= x + dx < L and 0 <= y + dy < L and j: bd.append((x * L + y, (x + dx) * L + y + dy)); J.append((j, dx * dy != 0))
        s.bd = np.array(bd, np.int32); s.dg = np.array([j / 4 for j, _ in J]); s.od = np.array([j / 2 * (1 if diag else -1) for j, diag in J]); s.nb = len(bd)
class State:
    def __init__(s, g, h, p): s.g, s.h = g, h; s.set(p)
    def set(s, p):
        g = s.g; s.p = {k: np.ascontiguousarray(p[k], np.float32) for k in KEYS}; s.J = (s.p['J'][g.pair] * (1 - np.eye(g.N, dtype=np.float32))).astype(np.float32).copy(); s.b = s.p['b'][g.site].copy()
        s.args = (g.N, g.K ** 2, ptr(s.J), ptr(s.p['W']), ptr(s.p['B']), ptr(s.b)) + tuple(ptr(s.p[k]) for k in ('a', 'c', 'a2', 'c2')) + (ptr(g.nbr),)
    def sweep(s, X, S, ns): a = ctypes.c_double(); lib.sweep(*s.args, len(X), ptr(X), ptr(S), ns, s.h.nb, ptr(s.h.bd), ctypes.byref(a)); return a.value
    def eloc(s, X): E = np.empty(2 * len(X)); lib.eloc(*s.args, len(X), ptr(X), s.h.nb, ptr(s.h.bd), ptr(s.h.dg), ptr(s.h.od), ptr(E)); return E[::2] + 1j * E[1::2]
    def grads(s, X): g = s.g; n = sum(v.size for v in s.p.values()); O = np.empty((2 * len(X), n), np.float32); lib.grads(*s.args, ptr(g.pair), g.npair, ptr(g.site), g.nsite, len(X), ptr(X), ptr(O), n); return O
def start(rng, n, N): X = np.ones((n, N), np.int8); X[:, N // 2:] = -1; return rng.permuted(X, axis=1).copy()
def neel(rng, n, L): X = np.tile(np.where(np.add.outer(np.arange(L), np.arange(L)) % 2, 1, -1).ravel(), (n, 1)); return (X * rng.choice([-1, 1], (n, 1))).astype(np.int8).copy()
def evaluate(st, seed, n=2048, blocks=20, burn=100, gap=4):
    rng = np.random.default_rng(seed); X = start(rng, n, st.g.N); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64); st.sweep(X, S, burn); E = []
    for _ in range(blocks): st.sweep(X, S, gap); E.append(st.eloc(X))
    E = np.array(E); c = E.real.mean(0); return E.real.mean(), c.std(ddof=1) / n ** .5, (np.abs(E - E.mean()) ** 2).mean(), E.imag.mean()
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('L', type=int); ap.add_argument('J2', type=float); ap.add_argument('out'); ap.add_argument('--init'); ap.add_argument('--K', type=int, default=7); ap.add_argument('--samples', type=int, default=2048); ap.add_argument('--gap', type=int, default=2)
    ap.add_argument('--steps', type=int, default=100); ap.add_argument('--lr', type=float, default=.05); ap.add_argument('--lr-end', type=float, default=.01); ap.add_argument('--diag', type=float, default=1e-3); ap.add_argument('--eval', type=int, default=20); ap.add_argument('--cap', type=float, default=.3)
    ap.add_argument('--threads', type=int); ap.add_argument('--seed', type=int, default=0); a = ap.parse_args()
    g = Geo(a.L, a.K); h = Ham(a.L, a.J2); os.makedirs(a.out, exist_ok=True); f = a.out + '/s.npz'; rng = np.random.default_rng(a.seed + 7); n = a.samples; k0 = 0; G = F = 16; r = rng.standard_normal
    p = dict(J=np.zeros(g.npair), W=.1 * r((a.K ** 2, F)), B=.3 * r((F, G)), b=np.zeros((g.nsite, G)), c=.01 * r(G), a=np.zeros(F), c2=.01 * r(G), a2=np.zeros(F)); rng = np.random.default_rng(a.seed + 8); X = start(rng, n, g.N); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64)
    src = f if os.path.exists(f) else a.init
    if src:
        z = np.load(src); p = {k: z[k] for k in KEYS}; X = z['x'].copy() if z['x'].shape == X.shape else X
        if src == f: k0 = int(z['step'])
    st = State(g, h, p); sz = np.cumsum([st.p[k].size for k in KEYS])[:-1]; st.sweep(X, S, 30); t0 = last = time.time(); H = []; print('parameters', sum(v.size for v in st.p.values()), 'start at', k0, 'damping', a.diag, flush=True)
    for s in range(k0, a.steps):
        acc = st.sweep(X, S, a.gap); E = st.eloc(X); O = st.grads(X).astype(np.float64); H.append((E.real.mean(), (np.abs(E - E.mean()) ** 2).mean())); m, sd = np.median(E.real), E.real.std(); e = np.clip(E.real, m - 8 * sd, m + 8 * sd) + 1j * np.clip(E.imag, -8 * sd, 8 * sd); e -= e.mean()
        O[::2] -= O[::2].mean(0); O[1::2] -= O[1::2].mean(0); O /= n ** .5; v = np.empty(2 * n); v[::2] = e.real; v[1::2] = e.imag; v /= n ** .5
        T = O.T @ O; T[np.diag_indices(len(T))] += a.diag * np.trace(T) / len(T) + 1e-10; d = sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), O.T @ v, check_finite=False)
        lr = a.lr_end + (a.lr - a.lr_end) * .5 * (1 + np.cos(np.pi * s / a.steps)); nr = float(np.linalg.norm(O @ d)); lr *= min(1., a.cap / max(lr * nr, 1e-9)); st.set({k: st.p[k] - (lr * q).reshape(st.p[k].shape).astype(np.float32) for k, q in zip(KEYS, np.split(d, sz))})
        if s % 10 == 9 or s == a.steps - 1: q = np.array(H[-10:]); print(f'{s+1} E/N {q[:,0].mean()/g.N:.6f} +- {(q[:,1].mean()/n/len(q))**.5/g.N:.6f} var/N {q[:,1].mean()/g.N:.5f} acc {acc:.2f} step {nr:.2f} size {np.abs(d).max():.1f} t {time.time()-t0:.0f}', flush=True)
        if time.time() - last > 240 or s == a.steps - 1: np.savez(a.out + '/tmp.npz', step=s + 1, x=X, L=a.L, J2=a.J2, K=a.K, **st.p); os.replace(a.out + '/tmp.npz', f); last = time.time()
    if a.eval: E, e, v, i = evaluate(st, 1000 + a.seed, blocks=a.eval); print(f'eval E/N {E/g.N:.6f} +- {e/g.N:.6f} var/N {v/g.N:.5f} imag {i/g.N:.6f}', flush=True)
if __name__ == '__main__': main()
