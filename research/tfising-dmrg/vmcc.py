#!/usr/bin/env python3
"""The state of vmc.py optimised with the compiled kernels of kern.cpp (same formula, same parameter file). Saves every few minutes and resumes."""
import argparse, ctypes, os, time, sys
if '--threads' in sys.argv: os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = sys.argv[sys.argv.index('--threads') + 1]
import numpy as np, scipy.linalg as sla
here = os.path.dirname(os.path.abspath(__file__)); lib = ctypes.CDLL(here + '/kern.so'); KEYS = ('J', 'W', 'B', 'b', 'c', 'a', 'm', 'd')
ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def orbits(L):
    a = np.arange(L * L).reshape(L, L); return np.array([np.rot90(t, k).ravel() for t in (a, a.T) for k in range(4)])
class Geo:
    def __init__(s, L, K, R0=2.9, per=False):
        s.per = per
        if per: return s.torus(L, K)
        N = L * L; g = orbits(L); s.L, s.K, s.N = L, K, N; s.site = np.unique(g.min(0), return_inverse=True)[1].astype(np.int32).ravel(); s.nsite = int(s.site.max()) + 1
        i, j = np.meshgrid(np.arange(N), np.arange(N), indexing='ij'); key = np.min([np.minimum(p[i], p[j]) * N + np.maximum(p[i], p[j]) for p in g], 0)
        u, inv = np.unique(key, return_inverse=True); full = inv.reshape(N, N); s.nfull = len(u)
        # couplings beyond distance R0 depend on the displacement only, which leaves far fewer parameters to fit; files keep one number per pair class
        xi, yi = np.divmod(np.arange(N), L); ddx, ddy = np.abs(xi[i] - xi[j]), np.abs(yi[i] - yi[j]); far = ddx ** 2 + ddy ** 2 > R0 ** 2; k2 = np.where(far, -1 - (np.minimum(ddx, ddy) * L + np.maximum(ddx, ddy)), full)
        v, t = np.unique(k2, return_inverse=True); s.pair = t.reshape(N, N).astype(np.int32).copy(); s.npair = len(v); s.up = np.zeros(s.nfull, int); s.up[full] = s.pair; s.cnt = np.bincount(full.ravel())
        r = K // 2; x, y = np.divmod(np.arange(N), L); dx, dy = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'); X, Y = x[:, None] + dx.ravel(), y[:, None] + dy.ravel()
        s.nbr = np.where((X >= 0) & (X < L) & (Y >= 0) & (Y < L), X * L + Y, N).astype(np.int32).copy()
        a = np.arange(N).reshape(L, L); s.ed = np.concatenate([np.stack([a[1:].ravel(), a[:-1].ravel()], 1), np.stack([a[:, 1:].ravel(), a[:, :-1].ravel()], 1)]).astype(np.int32).copy()
    def torus(s, L, K):      # periodic lattice: one site class, couplings by displacement; K <= L so that a window holds every site once
        assert K <= L; N = L * L; s.L, s.K, s.N = L, K, N; s.site = np.zeros(N, np.int32); s.nsite = 1; x, y = np.divmod(np.arange(N), L); f = lambda a: np.minimum(np.abs(a[:, None] - a), L - np.abs(a[:, None] - a)); dx, dy = f(x), f(y)
        v, t = np.unique(np.minimum(dx, dy) * L + np.maximum(dx, dy), return_inverse=True); s.pair = t.reshape(N, N).astype(np.int32).copy(); s.npair = s.nfull = len(v); s.disp = np.stack(np.divmod(v, L), 1); s.up = np.arange(s.npair); s.cnt = np.bincount(s.pair.ravel())
        r = np.arange(K) - K // 2; ex, ey = (q.ravel() for q in np.meshgrid(r, r, indexing='ij')); s.nbr = (((x[:, None] + ex) % L) * L + (y[:, None] + ey) % L).astype(np.int32).copy()
        s.ed = np.concatenate([np.stack([np.arange(N), ((x + 1) % L) * L + y], 1), np.stack([np.arange(N), x * L + (y + 1) % L], 1)]).astype(np.int32).copy()
    def tie(s, J): return (np.bincount(s.up, J * s.cnt, minlength=s.npair) / np.bincount(s.up, s.cnt, minlength=s.npair)).astype(np.float32)
class State:
    def __init__(s, geo, p): s.g = geo; s.set(p)
    def set(s, p):
        g = s.g; s.p = {k: np.ascontiguousarray(p[k], np.float32) for k in KEYS}; s.F, s.G = s.p['B'].shape
        s.J = (s.p['J'][g.pair] * (1 - np.eye(g.N, dtype=np.float32))).astype(np.float32).copy(); s.b = s.p['b'][g.site].copy(); s.m = s.p['m'][g.site].copy()
        s.head = (g.N, g.K ** 2, s.F, s.G); s.args = s.head + (ptr(s.J), ptr(s.p['W']), ptr(s.p['B']), ptr(s.b), ptr(s.p['a']), ptr(s.p['c']), ptr(s.m), ptr(s.p['d']), ptr(g.nbr))
    def sweep(s, X, S, ns): acc = ctypes.c_double(); lib.sweep(*s.args, len(X), ptr(X), ptr(S), ns, ctypes.byref(acc)); return acc.value
    def eloc(s, X, h): E = np.empty(len(X)); lib.eloc(*s.args, len(X), ptr(X), ctypes.c_float(h), len(s.g.ed), ptr(s.g.ed), ptr(E)); return E
    def grads(s, X):
        g = s.g; np_ = sum(s.p[k].size for k in KEYS); O = np.empty((len(X), np_), np.float32)
        lib.grads(*s.head, ptr(s.p['W']), ptr(s.p['B']), ptr(s.b), ptr(s.p['a']), ptr(s.p['c']), ptr(s.m), ptr(s.p['d']), ptr(g.nbr), ptr(g.pair), g.npair, ptr(g.site), g.nsite, len(X), ptr(X), ptr(O), np_); return O
def params(z, g): return {k: z[k] if k in z else np.zeros(g.nsite if k == 'm' else z['a'].shape, np.float32) for k in KEYS}      # older files have no odd part
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('L', type=int); ap.add_argument('h', type=float); ap.add_argument('out'); ap.add_argument('--init')
    ap.add_argument('--K', type=int, default=7); ap.add_argument('--F', type=int, default=16); ap.add_argument('--G', type=int, default=16); ap.add_argument('--samples', type=int, default=4096); ap.add_argument('--gap', type=int, default=2)
    ap.add_argument('--steps', type=int, default=300); ap.add_argument('--lr', type=float, default=.05); ap.add_argument('--lr-end', type=float, default=.005); ap.add_argument('--diag', type=float, default=1e-3); ap.add_argument('--mu', type=float, default=.9)
    ap.add_argument('--field', type=float, default=0, help='added to the odd site terms at the start, to leave the symmetric saddle'); ap.add_argument('--eval', type=int, default=0); ap.add_argument('--threads', type=int); ap.add_argument('--per', action='store_true', help='periodic lattice'); ap.add_argument('--seed', type=int, default=0); a = ap.parse_args()
    g = Geo(a.L, a.K, per=a.per); os.makedirs(a.out, exist_ok=True); f = a.out + '/vmc.npz'; rng = np.random.default_rng(a.seed + 7); k0 = 0; prev = None; n = a.samples
    X = (np.where(rng.random((n, 1)) < .5, 1, -1) * np.where(rng.random((n, g.N)) < .8, 1, -1)).astype(np.int8); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64)
    src = f if os.path.exists(f) else a.init
    if src:
        z = np.load(src); p = params(z, g); p['J'] = g.tie(p['J'])
        if a.field: p['m'] = p['m'] + np.float32(a.field)
        if src == f: k0 = int(z['step']); X = z['x'].astype(np.int8) if z['x'].shape == X.shape else X
    else: F, G = a.F, a.G; r = rng.standard_normal; p = dict(J=np.zeros(g.npair), W=.1 * r((a.K ** 2, F)), B=.3 * r((F, G)), b=np.zeros((g.nsite, G)), c=.01 * r(G), a=np.zeros(F), m=np.full(g.nsite, a.field), d=np.zeros(F))
    st = State(g, p); sz = np.cumsum([st.p[k].size for k in KEYS])[:-1]; st.sweep(X, S, 30); t0 = last = time.time(); H = []; print('parameters', sum(v.size for v in st.p.values()), 'start at', k0, flush=True)
    for s in range(k0, a.steps):
        acc = st.sweep(X, S, a.gap); t1 = time.time(); E = st.eloc(X, a.h); t2 = time.time(); O = st.grads(X); t3 = time.time(); m, sd = np.median(E), E.std(); H.append((E.mean(), E.var())); E = np.clip(E, m - 8 * sd, m + 8 * sd)
        O -= O.mean(0); O /= n ** .5; e = ((E - E.mean()) / n ** .5).astype(np.float32); prev = np.zeros(O.shape[1], np.float32) if prev is None else prev
        O = O.astype(np.float64); e = e.astype(np.float64); r = e - a.mu * (O @ prev)      # double precision: the damping can be 1e-6 of the mean diagonal
        if n <= O.shape[1]: T = O @ O.T; T[np.diag_indices(n)] += a.diag * np.trace(T) / n + 1e-9; d = O.T @ sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), r, check_finite=False) + a.mu * prev
        else: T = O.T @ O; T[np.diag_indices(len(T))] += a.diag * np.trace(T) / len(T) + 1e-9; d = sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), O.T @ r, check_finite=False) + a.mu * prev
        prev = d; lr = a.lr_end + (a.lr - a.lr_end) * .5 * (1 + np.cos(np.pi * s / a.steps)); nr = float(np.linalg.norm(O @ d)); lr *= min(1., .3 / max(lr * nr, 1e-9))
        st.set({k: st.p[k] - (lr * v).reshape(st.p[k].shape).astype(np.float32) for k, v in zip(KEYS, np.split(d, sz))}); t4 = time.time()
        if s % 10 == 9 or s == a.steps - 1: q = np.array(H[-10:]); print(f'{s+1} E {q[:,0].mean():.5f} +- {(q[:,1].mean()/n/len(q))**.5:.5f} var {q[:,1].mean():.4f} acc {acc:.2f} step {nr:.2f} t {time.time()-t0:.0f} (eloc {t2-t1:.2f} grad {t3-t2:.2f} solve {t4-t3:.2f})', flush=True)
        if time.time() - last > 240 or s == a.steps - 1: np.savez(a.out + '/tmp.npz', step=s + 1, x=X, L=a.L, h=a.h, K=a.K, per=a.per, **{**st.p, 'J': st.p['J'][g.up]}); os.replace(a.out + '/tmp.npz', f); last = time.time()
    if a.eval:
        st.sweep(X, S, 100); E = []
        for r in range(a.eval): st.sweep(X, S, 5); E.append(st.eloc(X, a.h))
        E = np.array(E); c = E.mean(0); print(f'eval E {E.mean():.5f} +- {c.std() / len(c) ** .5:.5f} per site {E.mean() / g.N:.8f} var {E.var():.5f} n {E.size}', flush=True)
if __name__ == '__main__': main()
