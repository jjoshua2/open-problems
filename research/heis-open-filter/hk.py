#!/usr/bin/env python3
"""Deep filter state for the open L x L Heisenberg model (kernels in hk.cpp). Site and pair classes depend on the distance to the edges up to a limit, so the numbers carry over to other L.
python hk.py L OUT [--init FILE] --layers 3 --samples 4096 --steps 300. Saves every 4 minutes and resumes."""
import argparse, ctypes, os, sys, time
if '--threads' in sys.argv: os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = sys.argv[sys.argv.index('--threads') + 1]
import numpy as np, scipy.linalg as sla
here = os.path.dirname(os.path.abspath(__file__)); lib = ctypes.CDLL(here + '/hkern.so'); ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def nbrs(L, K): x, y = np.divmod(np.arange(L * L), L); r = K // 2; dx, dy = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'); X, Y = x[:, None] + dx.ravel(), y[:, None] + dy.ravel(); return np.where((X >= 0) & (X < L) & (Y >= 0) & (Y < L), X * L + Y, L * L).astype(np.int32).copy()
class Geo:
    def __init__(s, L, D=5, R0=2.9, far=None):
        N = L * L; s.L, s.N = L, N; x, y = np.divmod(np.arange(N), L); e = lambda q: np.minimum(np.minimum(q, L - 1 - q), D); ex, ey = e(x), e(y); lo, hi = np.minimum(ex, ey), np.maximum(ex, ey)
        s.skeys, t = np.unique(lo * 100 + hi, return_inverse=True); s.site = t.ravel().astype(np.int32); s.nsite = len(s.skeys)
        dx, dy = np.abs(x[:, None] - x), np.abs(y[:, None] - y); a, b = np.minimum(dx, dy), np.maximum(dx, dy); near = dx ** 2 + dy ** 2 <= R0 ** 2
        # near pairs: displacement and edge classes of both ends along the short and long direction; far pairs: displacement only
        sw = dx > dy; u = [np.where(sw, p[:, None], q[:, None]) for p, q in ((ey, ex), (ex, ey))]; v = [np.where(sw, p, q) for p, q in ((ey, ex), (ex, ey))]      # (short, long) edge distances of i and of j
        eq = dx == dy; k1 = (u[0] * 10 + u[1]) * 100 + v[0] * 10 + v[1]; k2 = (v[0] * 10 + v[1]) * 100 + u[0] * 10 + u[1]; k3 = (u[1] * 10 + u[0]) * 100 + v[1] * 10 + v[0]; k4 = (v[1] * 10 + v[0]) * 100 + u[1] * 10 + u[0]
        m = np.minimum(k1, k2); m = np.where(eq, np.minimum(m, np.minimum(k3, k4)), m); key = (a * 1000 + b) * 100000 + np.where(near, m + 1, 0)
        s.pkeys, t = np.unique(key, return_inverse=True); s.pair = t.reshape(N, N).astype(np.int32).copy(); s.npair = len(s.pkeys)
        s.n7, s.n5 = nbrs(L, 7), nbrs(L, 5); s.ep = np.where(np.add.outer(np.arange(L), np.arange(L)).ravel() % 2, 1, -1).astype(np.int8); q = np.arange(N).reshape(L, L); s.bd = np.concatenate([np.stack([q[1:].ravel(), q[:-1].ravel()], 1), np.stack([q[:, 1:].ravel(), q[:, :-1].ravel()], 1)]).astype(np.int32).copy()
def shapes(g, nl): return [('J', (g.npair,)), ('W', (49, 16)), ('D2', (25, 16)), ('B2', (16, 16))] + ([('D3', (25, 16)), ('B3', (16, 16))] if nl > 2 else []) + [('a', (4, 16)), ('c2', (4, 16))] + ([('c3', (4, 16))] if nl > 2 else []) + [('b2', (g.nsite, 16))] + ([('b3', (g.nsite, 16))] if nl > 2 else []) + [('gl', (5,))]
def grow(v, z):      # older files have no dependence on the staggered moment
    o = np.zeros(z, np.float32)
    if v is not None: v = np.asarray(v, np.float32); o[(0,) if v.ndim < len(z) else ...] = v
    return o
class State:
    def __init__(s, g, nl, p): s.g, s.nl, s.sh = g, nl, shapes(g, nl); s.set(p)
    def set(s, p):
        g = s.g; s.p = {k: grow(p.get(k), z) for k, z in s.sh}; s.J = (s.p['J'][g.pair] * (1 - np.eye(g.N, dtype=np.float32))).astype(np.float32).copy(); z = np.zeros(1, np.float32); q = lambda k: s.p.get(k, z); s.b = [s.p[k][g.site].copy() if k in s.p else z for k in ('b2', 'b3')]
        s.args = (g.N, s.nl, ptr(s.J)) + tuple(ptr(q(k)) for k in ('W', 'D2', 'B2', 'D3', 'B3', 'a', 'c2', 'c3')) + (ptr(s.b[0]), ptr(s.b[1]), ptr(s.p['gl']), ptr(g.n7), ptr(g.n5), ptr(g.ep)); s.z = z
    def flat(s): return np.concatenate([s.p[k].ravel() for k, _ in s.sh]).astype(np.float64)
    def add(s, d):
        i, p = 0, {}
        for k, z in s.sh: n = int(np.prod(z)); p[k] = s.p[k] + d[i:i + n].reshape(z).astype(np.float32); i += n
        s.set(p)
    def sweep(s, X, S, ns): a = ctypes.c_double(); lib.sweep(*s.args, len(X), ptr(X), ptr(S), ns, len(s.g.bd), ptr(s.g.bd), ctypes.byref(a)); return a.value
    def eloc(s, X): E = np.empty(len(X)); lib.eloc(*s.args, len(X), ptr(X), len(s.g.bd), ptr(s.g.bd), ptr(E)); return E
    def logpsi(s, X): E = np.empty(len(X)); lib.logpsi(*s.args, len(X), ptr(X), ptr(E)); return E
    def grads(s, X): g = s.g; n = sum(v.size for v in s.p.values()); O = np.empty((len(X), n), np.float32); lib.grads(*s.args, ptr(g.pair), g.npair, ptr(g.site), g.nsite, len(X), ptr(X), ptr(O), n); return O
def carry(z, g, nl, L0, rng):      # numbers of another size: classes matched by key; far pairs beyond its range get the last value scaled by 1/r
    g0 = Geo(L0); p = {k: z[k] for k in z.files if k in dict(shapes(g, nl))}; r = rng.standard_normal; d = dict(zip(g0.pkeys, z['J'])); J = np.zeros(g.npair); ds = np.array([k // 100000 for k in g0.pkeys]); rr = np.hypot(ds // 1000, ds % 1000); ok = rr > .6 * L0; tail = np.mean(z['J'][ok] * rr[ok])
    for i, k in enumerate(g.pkeys):
        q = k // 100000; R = np.hypot(q // 1000, q % 1000)
        if k in d and (R < .8 * L0 or g.L <= L0): J[i] = d[k]
        elif k % 100000 and R < 3: J[i] = np.mean([v for kk, v in d.items() if kk // 100000 == q])
        else: J[i] = tail / R if R else 0
    p['J'] = J
    for k in ('b2', 'b3'):
        if k in p: e = dict(zip(g0.skeys, z[k])); p[k] = np.array([e.get(q, z[k][-1]) for q in g.skeys])
    if nl > 2 and 'B3' not in p: p.update(D3=.02 * r((25, 16)), B3=.3 * r((16, 16)), c3=np.zeros(16), b3=np.zeros((g.nsite, 16))); p['D3'][12] += .5
    return p
def start(rng, n, L): x = np.ones((n, L * L), np.int8); x[:, L * L // 2:] = -1; m = np.where(np.add.outer(np.arange(L), np.arange(L)).ravel() % 2, 1, -1).astype(np.int8); y = np.tile(m, (n, 1)) * rng.choice([-1, 1], (n, 1)).astype(np.int8); return np.where(np.arange(n)[:, None] % 2 == 0, rng.permuted(x, axis=1), y).astype(np.int8).copy()
def evaluate(st, seed, n=2048, blocks=20, burn=100, gap=4, X=None):
    rng = np.random.default_rng(seed); X = start(rng, n, st.g.L) if X is None else X.copy(); n = len(X); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64); st.sweep(X, S, burn); E = []
    for _ in range(blocks): st.sweep(X, S, gap); E.append(st.eloc(X))
    E = np.array(E); c = E.mean(0); return E.mean(), c.std(ddof=1) / n ** .5, E.var(), X
def main():
    ap = argparse.ArgumentParser(); A = ap.add_argument; A('L', type=int); A('out'); A('--init'); A('--layers', type=int, default=3); A('--samples', type=int, default=4096); A('--gap', type=int, default=2); A('--steps', type=int, default=300); A('--lr', type=float, default=.05); A('--lr-end', type=float, default=.01); A('--diag', type=float, default=1e-5); A('--mu', type=float, default=0.)
    A('--eval', type=int, default=20); A('--mz2', type=float, default=0., help='set the squared staggered moment of a new start to this value'); A('--cap', type=float, default=.3); A('--threads', type=int); A('--seed', type=int, default=0); a = ap.parse_args(); g = Geo(a.L); os.makedirs(a.out, exist_ok=True); f = a.out + '/s.npz'; rng = np.random.default_rng(a.seed + 7); n, nl, k0 = a.samples, a.layers, 0; r = rng.standard_normal; prev = 0.
    p = dict(J=np.zeros(g.npair), W=.1 * r((49, 16)), D2=.02 * r((25, 16)), B2=.3 * r((16, 16)), D3=.02 * r((25, 16)), B3=.3 * r((16, 16)), a=np.zeros(16), c2=.01 * r(16), c3=.01 * r(16), b2=np.zeros((g.nsite, 16)), b3=np.zeros((g.nsite, 16))); p['D2'][12] += .5; p['D3'][12] += .5
    X = start(rng, n, a.L); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64); src = f if os.path.exists(f) else a.init
    if src:
        z = np.load(src); p = {k: z[k] for k in z.files} if src == f else carry(z, g, nl, int(z['L']), rng)
        if src == f: k0 = int(z['step'])
        if 'x' in z.files and z['x'].shape[1] == g.N: X = np.resize(z['x'], X.shape).astype(np.int8).copy()
    st = State(g, nl, p); st.sweep(X, S, 30 if src != f else 3); t0 = last = time.time(); H = []
    if a.mz2 and src != f:
        for i in range(25): st.sweep(X, S, 15); w = ((X @ g.ep.astype(np.int32) / 2 / g.N) ** 2) / .12; q = dict(st.p); q['gl'] = q['gl'].copy(); q['gl'][0] += np.clip((a.mz2 / .12 - w.mean()) / (2 * w.var()), -1, 1) * .7; st.set(q); i % 8 == 0 and print('order', w.mean() * .12, q['gl'], flush=True)
    avg = None; print('parameters', len(st.flat()), 'pairs', g.npair, 'start at', k0, flush=True)
    for s in range(k0, a.steps):
        acc = st.sweep(X, S, a.gap); E = st.eloc(X); O = st.grads(X).astype(np.float64); H.append((E.mean(), E.var(), ((X @ g.ep.astype(np.int32) / 2 / g.N) ** 2).mean())); m, sd = np.median(E), E.std(); e = np.clip(E, m - 6 * sd, m + 6 * sd); e -= e.mean(); O -= O.mean(0); O /= n ** .5; sc = np.sqrt((O ** 2).sum(0)); sc = 1 / np.maximum(sc, 1e-4 * np.median(sc)); O *= sc; v = e / n ** .5
        if a.mu: v = v - a.mu * (O @ (prev / sc)) if np.ndim(prev) else v
        if n <= O.shape[1]: T = O @ O.T; T[np.diag_indices(n)] += a.diag * np.trace(T) / n + 1e-10; d = O.T @ sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), v, check_finite=False)
        else: T = O.T @ O; T[np.diag_indices(len(T))] += a.diag * np.trace(T) / len(T) + 1e-10; d = sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), O.T @ v, check_finite=False)
        if a.mu and np.ndim(prev): d = d + a.mu * prev / sc
        prev = d * sc
        lr = a.lr_end + (a.lr - a.lr_end) * .5 * (1 + np.cos(np.pi * s / a.steps)); nr = float(np.linalg.norm(O @ d)); d = d * sc; lr *= min(1., a.cap / max(lr * nr, 1e-9)); st.add(-lr * d)
        if s >= .8 * a.steps: q = st.flat(); avg = (q, 1) if avg is None else (avg[0] + q, avg[1] + 1)
        if s % 10 == 9 or s == a.steps - 1: q = np.array(H[-10:]); print(f'{s+1} E/N {q[:,0].mean()/g.N:.6f} +- {(q[:,1].mean()/n/len(q))**.5/g.N:.6f} var/N {q[:,1].mean()/g.N:.5f} mz2 {q[:,2].mean():.4f} acc {acc:.2f} step {nr:.2f} t {time.time()-t0:.0f}', flush=True)
        if time.time() - last > 240 or s == a.steps - 1: np.savez(a.out + '/tmp.npz', step=s + 1, x=X, L=a.L, layers=nl, **st.p); os.replace(a.out + '/tmp.npz', f); last = time.time()
    if avg: st.add(avg[0] / avg[1] - st.flat()); np.savez(a.out + '/avg.npz', x=X, L=a.L, layers=nl, **st.p)
    if a.eval: E, e, v, _ = evaluate(st, 1000 + a.seed, blocks=a.eval); print(f'eval of the mean weights E/N {E/g.N:.6f} +- {e/g.N:.6f} var/N {v/g.N:.5f}', flush=True)
if __name__ == '__main__': main()
