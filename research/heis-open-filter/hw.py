#!/usr/bin/env python3
"""Symmetric filter state for the open L x L Heisenberg model (kernels in hw.cpp). Channels come in groups of 8, one for each rotation and reflection of the square, so the state has the full
symmetry of the open square with few free numbers. Site and pair classes depend on the distance to the edges up to a limit, so the numbers carry over to other L.
python hw.py L OUT [--init FILE] --V 4 2 --layers 2 --samples 4096 --steps 300. Saves every 4 minutes and resumes."""
import argparse, ctypes, os, sys, time
if '--threads' in sys.argv: os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = sys.argv[sys.argv.index('--threads') + 1]
import numpy as np, scipy.linalg as sla
here = os.path.dirname(os.path.abspath(__file__)); ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p); GR = [np.array(m) for m in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]], [[1, 0], [0, -1]], [[-1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1], [-1, 0]])]
def nbrs(L, K): x, y = np.divmod(np.arange(L * L), L); r = K // 2; dx, dy = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'); X, Y = x[:, None] + dx.ravel(), y[:, None] + dy.ravel(); return np.where((X >= 0) & (X < L) & (Y >= 0) & (Y < L), X * L + Y, L * L).astype(np.int32).copy()
class Geo:
    def __init__(s, L, D=5, R0=2.9):
        N = L * L; s.L, s.N = L, N; x, y = np.divmod(np.arange(N), L); e = lambda q: np.minimum(np.minimum(q, L - 1 - q), D); ex, ey = e(x), e(y); lo, hi = np.minimum(ex, ey), np.maximum(ex, ey)
        s.skeys, t = np.unique(lo * 100 + hi, return_inverse=True); s.site = t.ravel().astype(np.int32); s.nsite = len(s.skeys)
        dx, dy = np.abs(x[:, None] - x), np.abs(y[:, None] - y); a, b = np.minimum(dx, dy), np.maximum(dx, dy); near = dx ** 2 + dy ** 2 <= R0 ** 2
        # near pairs: displacement and edge classes of both ends along the short and long direction; far pairs: displacement only
        sw = dx > dy; u = [np.where(sw, p[:, None], q[:, None]) for p, q in ((ey, ex), (ex, ey))]; v = [np.where(sw, p, q) for p, q in ((ey, ex), (ex, ey))]
        eq = dx == dy; k1 = (u[0] * 10 + u[1]) * 100 + v[0] * 10 + v[1]; k2 = (v[0] * 10 + v[1]) * 100 + u[0] * 10 + u[1]; k3 = (u[1] * 10 + u[0]) * 100 + v[1] * 10 + v[0]; k4 = (v[1] * 10 + v[0]) * 100 + u[1] * 10 + u[0]
        m = np.minimum(k1, k2); m = np.where(eq, np.minimum(m, np.minimum(k3, k4)), m); key = (a * 1000 + b) * 100000 + np.where(near, m + 1, 0)
        s.pkeys, t = np.unique(key, return_inverse=True); s.pair = t.reshape(N, N).astype(np.int32).copy(); s.npair = len(s.pkeys); s.ep = np.where(np.add.outer(np.arange(L), np.arange(L)).ravel() % 2, 1, -1).astype(np.int8)
        s.n7, s.n5 = nbrs(L, 7), nbrs(L, 5); q = np.arange(N).reshape(L, L); s.bd = np.concatenate([np.stack([q[1:].ravel(), q[:-1].ravel()], 1), np.stack([q[:, 1:].ravel(), q[:, :-1].ravel()], 1)]).astype(np.int32).copy()
def shapes(g, V, nl):      # the tied numbers; n1, n2 groups of 8 channels
    n1, n2 = 2 * V[0], 2 * V[1]; o = [('J', (g.npair,)), ('W', (49, n1)), ('D2', (25, n1)), ('B2', (n1, n2, 8)), ('a', (4, n1)), ('c2', (4, n2)), ('b2', (g.nsite, n2)), ('gl', (5,))]
    return o + ([('D3', (25, n2)), ('B3', (n2, n2, 8)), ('c3', (4, n2)), ('b3', (g.nsite, n2))] if nl > 2 else [])
def turn(K): r = K // 2; q = np.stack(np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'), -1).reshape(-1, 2); return np.stack([((q @ np.linalg.inv(m).round().astype(int).T) + r) @ [K, 1] for m in GR], 1)      # index of g^-1 r
PROD = np.array([[next(k for k, m in enumerate(GR) if (m == np.linalg.inv(a).round().astype(int) @ b).all()) for b in GR] for a in GR])      # g^-1 g'
def ties(g, V, nl):
    out, off = {}, 0
    for k, z in shapes(g, V, nl):
        t = np.arange(int(np.prod(z))).reshape(z) + off; off += t.size
        if k[0] in 'WD': tr = turn(7 if k == 'W' else 5); t = np.stack([t[tr[:, h]] for h in range(8)], -1).reshape(len(t), -1)
        elif k[0] == 'B': t = t[:, :, PROD].transpose(0, 2, 1, 3).reshape(8 * z[0], 8 * z[1])
        elif k[0] in 'abc' : t = np.repeat(t, 8, 1)
        out[k] = t.astype(np.int32)
    return out, off
class State:
    def __init__(s, g, V, nl, p):
        s.g, s.V, s.nl, s.sh = g, V, nl, shapes(g, V, nl); s.lib = ctypes.CDLL(f'{here}/hw_{V[0]}_{V[1]}.lib'); s.t, s.np = ties(g, V, nl); s.tie = np.concatenate([s.t[k].ravel() for k, _ in s.sh]).astype(np.int32); s.set(np.concatenate([np.asarray(p[k], np.float64).reshape(z).ravel() for k, z in s.sh]))
    def set(s, v):
        g = s.g; s.v = v = np.asarray(v, np.float64); q = {k: v[t].astype(np.float32).copy() for k, t in s.t.items()}; s.J = (q['J'][g.pair] * (1 - np.eye(g.N, dtype=np.float32))).astype(np.float32).copy(); z = np.zeros(1, np.float32); q['b2'] = q['b2'][g.site].copy(); s.q = q
        if 'b3' in q: q['b3'] = q['b3'][g.site].copy()
        s.z = z; s.args = (g.N, s.nl, ptr(s.J)) + tuple(ptr(q.get(k, z)) for k in ('W', 'D2', 'B2', 'D3', 'B3', 'a', 'c2', 'c3', 'b2', 'b3', 'gl')) + (ptr(g.n7), ptr(g.n5), ptr(g.ep))
    def named(s): i, o = 0, {}; return {k: s.v[a:a + int(np.prod(z))].reshape(z) for (k, z), a in zip(s.sh, np.cumsum([0] + [int(np.prod(z)) for _, z in s.sh]))}
    def sweep(s, X, S, ns): a = ctypes.c_double(); s.lib.sweep(*s.args, len(X), ptr(X), ptr(S), ns, len(s.g.bd), ptr(s.g.bd), ctypes.byref(a)); return a.value
    def eloc(s, X): E = np.empty(len(X)); s.lib.eloc(*s.args, len(X), ptr(X), len(s.g.bd), ptr(s.g.bd), ptr(E)); return E
    def logpsi(s, X): E = np.empty(len(X)); s.lib.logpsi(*s.args, len(X), ptr(X), ptr(E)); return E
    def grads(s, X): g = s.g; O = np.empty((len(X), s.np), np.float32); s.lib.grads(*s.args, ptr(g.pair), g.npair, ptr(g.site), g.nsite, ptr(s.tie), len(s.tie), len(X), ptr(X), ptr(O), s.np); return O
def fresh(g, V, nl, rng):
    r = rng.standard_normal; p = {k: np.zeros(z) for k, z in shapes(g, V, nl)}; n1, n2 = 2 * V[0], 2 * V[1]; p['W'] = .1 * r((49, n1)); p['a'][0] = .003 * r(n1); p['c2'][0] = .01 * r(n2)
    for k in ('2', '3')[:nl - 1]: p['D' + k] = .02 * r(p['D' + k].shape); p['D' + k][12] += .5; p['B' + k] = (.3 / (len(p['B' + k]) / 2) ** .5) * r(p['B' + k].shape)
    if nl > 2: p['c3'][0] = .01 * r(n2)
    return p
def carry(z, g, V, nl, rng):      # start from a file of another size or a smaller network: classes matched by key, far pairs beyond its range scaled as 1/r, new channels start small
    L0 = int(z['L']); g0 = Geo(L0); p = fresh(g, V, nl, rng); p['a'][0] = p['c2'][0] = 0; d = dict(zip(g0.pkeys, z['J'])); J = np.zeros(g.npair); ds = np.array([k // 100000 for k in g0.pkeys]); rr = np.hypot(ds // 1000, ds % 1000); ok = (rr > .5 * L0) & (rr < .8 * L0); tail = np.mean(z['J'][ok] * rr[ok])
    for i, k in enumerate(g.pkeys):
        q = k // 100000; R = np.hypot(q // 1000, q % 1000)
        if k in d and (R < .7 * L0 or g.L <= L0): J[i] = d[k]
        elif k % 100000 and R < 3: J[i] = np.mean([v for kk, v in d.items() if kk // 100000 == q])
        else: J[i] = tail / R if R else 0
    p['J'] = J
    for k, zz in shapes(g, V, nl):
        if k == 'J' or k not in z.files: continue
        v = z[k]
        if k in ('b2', 'b3'): e = dict(zip(g0.skeys, v)); v = np.array([e.get(q, v[-1]) for q in g.skeys])
        p[k][tuple(slice(0, m) for m in v.shape)] = v
    if nl > 2 and 'c3' not in z.files: p['c3'][:] = 0
    return p
def start(rng, n, L): x = np.ones((n, L * L), np.int8); x[:, L * L // 2:] = -1; m = np.where(np.add.outer(np.arange(L), np.arange(L)).ravel() % 2, 1, -1).astype(np.int8); y = np.tile(m, (n, 1)) * rng.choice([-1, 1], (n, 1)).astype(np.int8); return np.where(np.arange(n)[:, None] % 2 == 0, rng.permuted(x, axis=1), y).astype(np.int8).copy()
def evaluate(st, seed, n=2048, blocks=20, burn=100, gap=4, X=None):
    rng = np.random.default_rng(seed); X = start(rng, n, st.g.L) if X is None else X.copy(); n = len(X); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64); st.sweep(X, S, burn); E = []
    for _ in range(blocks): st.sweep(X, S, gap); E.append(st.eloc(X))
    E = np.array(E); c = E.mean(0); return E.mean(), c.std(ddof=1) / n ** .5, E.var(), X
def load(f, g=None): z = np.load(f); g = g or Geo(int(z['L'])); return State(g, tuple(int(v) for v in z['V']), int(z['layers']), z), z
def main():
    ap = argparse.ArgumentParser(); A = ap.add_argument; A('L', type=int); A('out'); A('--init'); A('--V', type=int, nargs=2, default=(4, 2)); A('--layers', type=int, default=2); A('--samples', type=int, default=4096); A('--gap', type=int, default=2); A('--steps', type=int, default=300); A('--lr', type=float, default=.05); A('--lr-end', type=float, default=.01); A('--diag', type=float, default=1e-4); A('--mu', type=float, default=0.); A('--diag0', type=float, default=0., help='damping of the first step, falls to --diag over the first third')
    A('--eval', type=int, default=20); A('--cap', type=float, default=.3); A('--threads', type=int); A('--seed', type=int, default=0); a = ap.parse_args(); g = Geo(a.L); os.makedirs(a.out, exist_ok=True); f = a.out + '/s.npz'; rng = np.random.default_rng(a.seed + 7); n, nl, V, k0 = a.samples, a.layers, tuple(a.V), 0; prev = None
    p = fresh(g, V, nl, rng); X = start(rng, n, a.L); S = rng.integers(1, 2 ** 63, n, dtype=np.uint64); src = f if os.path.exists(f) else a.init
    if src:
        z = np.load(src); p = z if src == f else carry(z, g, V, nl, rng)
        if src == f: k0 = int(z['step'])
        if 'x' in z.files and z['x'].shape[1] == g.N: X = np.resize(z['x'], X.shape).astype(np.int8).copy()
    st = State(g, V, nl, p); st.sweep(X, S, 30 if src != f else 3); t0 = last = time.time(); H = []; avg = None; print('free numbers', st.np, 'pairs', g.npair, 'start at', k0, flush=True)
    for s in range(k0, a.steps):
        acc = st.sweep(X, S, a.gap); E = st.eloc(X); O = st.grads(X); H.append((E.mean(), E.var(), ((X @ g.ep.astype(np.int32) / 2 / g.N) ** 2).mean())); m = np.median(E); sd = 1.5 * np.median(abs(E - m)); e = np.clip(E, m - 6 * sd, m + 6 * sd); e -= e.mean(); O = O.astype(np.float64); O -= O.mean(0); O /= n ** .5; sc = np.sqrt((O ** 2).sum(0)); sc = 1 / np.maximum(sc, 1e-2 * np.median(sc)); O *= sc; v = e / n ** .5
        if a.mu and prev is not None: v = v - a.mu * (O @ (prev / sc))
        T = O.T @ O; T[np.diag_indices(len(T))] += a.diag * max(1., (a.diag0 or a.diag) / a.diag) ** max(0., 1 - 3 * s / a.steps); d = sla.cho_solve(sla.cho_factor(T, check_finite=False, overwrite_a=True), O.T @ v, check_finite=False)
        if a.mu and prev is not None: d = d + a.mu * prev / sc
        prev = d * sc; lr = a.lr_end + (a.lr - a.lr_end) * .5 * (1 + np.cos(np.pi * s / a.steps)); nr = float(np.linalg.norm(O @ d)); lr *= min(1., a.cap / max(lr * nr, 1e-9)); st.set(st.v - lr * d * sc)
        if s >= .8 * a.steps: avg = (st.v.copy(), 1) if avg is None else (avg[0] + st.v, avg[1] + 1)
        if s % 10 == 9 or s == a.steps - 1: q = np.array(H[-10:]); print(f'{s+1} E/N {q[:,0].mean()/g.N:.6f} +- {(q[:,1].mean()/n/len(q))**.5/g.N:.6f} var/N {q[:,1].mean()/g.N:.5f} mz2 {q[:,2].mean():.4f} acc {acc:.2f} step {nr:.2f} t {time.time()-t0:.0f}', flush=True)
        if time.time() - last > 240 or s == a.steps - 1: np.savez(a.out + '/tmp.npz', step=s + 1, x=X, L=a.L, V=V, layers=nl, **st.named()); os.replace(a.out + '/tmp.npz', f); last = time.time()
    if avg: st.set(avg[0] / avg[1]); np.savez(a.out + '/avg.npz', x=X, L=a.L, V=V, layers=nl, **st.named())
    if a.eval: E, e, v, _ = evaluate(st, 1000 + a.seed, blocks=a.eval); print(f'eval of the mean weights E/N {E/g.N:.6f} +- {e/g.N:.6f} var/N {v/g.N:.5f}', flush=True)
if __name__ == '__main__': main()
