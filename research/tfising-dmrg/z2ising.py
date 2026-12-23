#!/usr/bin/env python3
"""Two-site DMRG written for one model: the open L x L transverse-field Ising model, H = -sum XX - h sum Z along a snake.

The parity of the sites to the left (q = 0 or 1) labels every bond state, so a site tensor is one matrix (chi_l x chi_r)
whose physical index is q_l xor q_r, and a two-site tensor is two such matrices, one per parity q_m of the middle bond.
Operators X_j have one off-diagonal parity block each. Works in single precision; energies are shifted to keep the
rounding small, and the final number comes from the verifier's own double-precision contraction of the file.

  python z2ising.py L h SCHEDULE OUTDIR [--threads 4] [--lanczos 3] [--dtype f4] [--disk DIR]
SCHEDULE: chi:noise per sweep (there and back). A longer schedule continues a finished run."""
import argparse, json, os, sys, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import numpy as np, scipy.linalg as sla
from concurrent.futures import ThreadPoolExecutor

S = (1., -1.)

def bonds(L):
    pos = {(x, y): x * L + (y if x % 2 == 0 else L - 1 - y) for x in range(L) for y in range(L)}
    nb = [[] for _ in range(L * L)]
    for x in range(L):
        for y in range(L):
            for t in ((x + 1, y), (x, y + 1)):
                if t in pos: a, b = pos[x, y], pos[t]; nb[a].append(b); nb[b].append(a)
    return [sorted(v) for v in nb]

class Env:      # block of sites on one side: H (two blocks, shifted by e), and X_j as its [1,0] block K_j
    __slots__ = ('F', 'K', 'e')
    def __init__(s, F, K, e): s.F, s.K, s.e = F, K, e

class DMRG:
    def __init__(s, L, h, dt, threads, nlan, disk=None):
        s.L, s.h, s.n, s.dt, s.nlan, s.nb = L, h, L * L, dt, nlan, bonds(L)
        s.pool, s.nt, s.disk = ThreadPoolExecutor(threads), threads, disk
        n = s.n; one = np.ones((1, 1), dt)
        s.A = [one.copy() for _ in range(n)]; s.d = [(1, 0)] * (n + 1)      # all up, everything even
        s.env = {}
    # ---- environments
    def put(s, key, env):
        if s.disk:
            f = f'{s.disk}/{key[0]}{key[1]}'
            js = sorted(env.K); np.save(f + '.npy', np.concatenate([x.ravel() for x in env.F + [env.K[j] for j in js]])); s.env[key] = (js, env.F[0].shape[0], env.F[1].shape[0], env.e)
        else: s.env[key] = env
    def get(s, key):
        v = s.env[key]
        if not s.disk: return v
        js, a, b, e = v; x = np.load(f'{s.disk}/{key[0]}{key[1]}.npy'); o = a * a + b * b
        return Env([x[:a * a].reshape(a, a), x[a * a:o].reshape(b, b)], {j: x[o + k * a * b:o + (k + 1) * a * b].reshape(b, a) for k, j in enumerate(js)}, e)
    def edge(s): return Env([np.zeros((1, 1), s.dt), np.zeros((0, 0), s.dt)], {}, 0.)
    def grow(s, env, M, dl, dr, i, side):
        """Absorb site i, given as an isometry M (rows: bond of the block, columns: new bond)."""
        a, c = dl[0], dr[0]; m = [[M[:a, :c], M[:a, c:]], [M[a:, :c], M[a:, c:]]]
        ahead = (lambda j: j > i) if side == 'L' else (lambda j: j < i)
        F = list(s.pool.map(lambda q: sum(m[p][q].T @ (env.F[p] @ m[p][q]) - (s.h * S[p] * S[q]) * (m[p][q].T @ m[p][q]) for p in (0, 1)), (0, 1)))
        def one(j):
            K = env.K[j]; KA = [K @ m[0][q] for q in (0, 1)]     # rows of parity 1
            hit = None; new = None
            if j in s.nb[i]:
                hit = []
                for q in (0, 1): t = m[1][q].T @ KA[q]; hit.append(t + t.T)
            if any(ahead(k) for k in s.nb[j]):
                new = m[1][1].T @ KA[0] + (m[1][0].T @ KA[1]).T
            return j, hit, new
        K2 = {}
        for j, hit, new in s.pool.map(one, list(env.K)):
            if hit is not None: F[0] -= hit[0]; F[1] -= hit[1]
            if new is not None: K2[j] = new
        if any(ahead(k) for k in s.nb[i]): K2[i] = m[0][1].T @ m[0][0] + m[1][1].T @ m[1][0]
        nn = c + dr[1]; e = float(np.trace(F[0], dtype=np.float64) + np.trace(F[1], dtype=np.float64)) / nn
        for q in (0, 1): F[q] = (F[q] + F[q].T) / 2; F[q][np.diag_indices(F[q].shape[0])] -= e
        return Env(F, K2, env.e + e)
    # ---- effective Hamiltonian on sites i, i+1; M = [M_0, M_1]
    def setup(s, i, lo, ro):
        jobs, L, R = [], lo.K, ro.K
        for j in L:
            f = s.nb[j]; jobs.append((j, i in f, i + 1 in f, [k for k in R if k in f]))
        jr = [(k, i in s.nb[k], i + 1 in s.nb[k]) for k in R]
        jr = [t for t in jr if t[1] or t[2]]
        a, b = s.d[i]; c, e = s.d[i + 2]
        sl = np.r_[np.ones(a), -np.ones(b)].astype(s.dt); sr = np.r_[np.ones(c), -np.ones(e)].astype(s.dt)
        on = [(-s.h * S[q] * (sl[:, None] + sr[None])).astype(s.dt) for q in (0, 1)]
        s.eff = (lo, ro, jobs, jr, on, a, c)
    def apply(s, M):
        lo, ro, jobs, jr, on, a, c = s.eff; dt = s.dt
        def KL(K, X): 
            Y = np.empty_like(X); np.matmul(K.T, X[a:], out=Y[:a]); np.matmul(K, X[:a], out=Y[a:]); return Y
        def XK(X, K):
            Y = np.empty_like(X); np.matmul(X[:, c:], K, out=Y[:, :c]); np.matmul(X[:, :c], K.T, out=Y[:, c:]); return Y
        tasks = [('D', q, None) for q in (0, 1)] + [('L', q, t) for t in jobs for q in (0, 1)] + [('R', q, t) for t in jr for q in (0, 1)]
        def work(w):
            out = [None, None]
            def add(q, X):
                if out[q] is None: out[q] = X
                else: out[q] += X
            for kind, q, t in it:
                X = M[q]
                if kind == 'D':
                    Y = on[q] * X - M[1 - q]
                    Y[:a] += lo.F[0] @ X[:a]; Y[a:] += lo.F[1] @ X[a:]
                    Y[:, :c] += X[:, :c] @ ro.F[0]; Y[:, c:] += X[:, c:] @ ro.F[1]; add(q, Y)
                elif kind == 'L':
                    j, hi, hi1, rs = t; Y = KL(lo.K[j], X); np.negative(Y, out=Y)
                    if rs: add(1 - q, XK(Y, sum(ro.K[k] for k in rs) if len(rs) > 1 else ro.K[rs[0]]))
                    if hi1: add(1 - q, Y.copy() if hi else Y)
                    if hi: add(q, Y)
                else:
                    k, hi, hi1 = t; Y = XK(X, ro.K[k]); np.negative(Y, out=Y)
                    if hi: add(1 - q, Y.copy() if hi1 else Y)
                    if hi1: add(q, Y)
            return out
        it = iter(tasks); it = _Locked(it)
        res = list(s.pool.map(work, range(s.nt))); tot = []
        for q in (0, 1):
            p = [r[q] for r in res if r[q] is not None]; t = p[0]
            for x in p[1:]: t += x
            tot.append(t)
        return tot
    def lanczos(s, M):
        dot = lambda A, B: float(np.vdot(A[0], B[0])) + float(np.vdot(A[1], B[1]))
        nr = dot(M, M) ** .5; v = [x / s.dt(nr) for x in M]; V, al, be = [v], [], []
        for k in range(s.nlan):
            w = s.apply(v); al.append(dot(v, w))
            if k == s.nlan - 1: break
            for q in (0, 1):
                w[q] -= s.dt(al[-1]) * v[q]
                if k: w[q] -= s.dt(be[-1]) * V[-2][q]
            b = dot(w, w) ** .5
            if b < 1e-6: break
            be.append(b); v = [x / s.dt(b) for x in w]; V.append(v)
        ev, U = np.linalg.eigh(np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(be[:len(al) - 1], -1)) if len(al) > 1 else (np.array(al), np.ones((1, 1)))
        u = U[:, 0]; X = [sum(s.dt(c) * w[q] for c, w in zip(u, V)) for q in (0, 1)]
        nr = dot(X, X) ** .5
        return ev[0], [x / s.dt(nr) for x in X]
    def split(s, M, chi, noise, env):
        """Isometry on the row side of M_q (kept columns sorted by parity) and the rest."""
        f8 = np.float64
        rho = list(s.pool.map(lambda q: (lambda y: y @ y.T)(M[q].astype(f8)), (0, 1)))
        if noise:
            a = env.F[0].shape[0]
            for K in env.K.values():
                for q in (0, 1):
                    Y = np.concatenate([K.T @ M[q][a:], K @ M[q][:a]]).astype(f8); rho[1 - q] += noise * (Y @ Y.T)
            for q in (0, 1):
                Y = M[q].copy(); Y[a:] *= -1; rho[1 - q] += noise * (Y @ Y.T).astype(f8)
        E = list(s.pool.map(lambda r: sla.eigh(r, driver='evd', check_finite=False, overwrite_a=True), rho))
        w = np.concatenate([E[0][0], E[1][0]]); w = np.maximum(w, 0); o = np.sort(w)[::-1]; tot = o.sum()
        cut = max(o[min(chi, len(o)) - 1], 1e-15 * tot)
        U = [e[1][:, e[0] >= cut][:, ::-1] for e in E]
        err = 1 - sum(e[0][e[0] >= cut].sum() for e in E) / tot
        p = o[:chi] / tot; p = p[p > 1e-300]
        U = [u.astype(s.dt) for u in U]
        return U, [U[q].T @ M[q] for q in (0, 1)], (U[0].shape[1], U[1].shape[1]), err, float(-(p * np.log(p)).sum())
    def bond(s, i, chi, noise, right):
        A, d = s.A, s.d; c = d[i + 1][0]
        th = [A[i][:, :c] @ A[i + 1][:c], A[i][:, c:] @ A[i + 1][c:]]
        lo, ro = s.get(('L', i)), s.get(('R', i + 2)); s.setup(i, lo, ro)
        e, th = s.lanczos(th); s.E = e + lo.e + ro.e
        if right: U, C, dm, err, S = s.split(th, chi, noise, lo)
        else: U, C, dm, err, S = s.split([t.T for t in th], chi, noise, ro)
        s.err, s.Smax = max(s.err, err), max(s.Smax, S); s.d[i + 1] = dm
        iso, cen = np.concatenate(U, 1), np.concatenate(C, 0)
        cen /= np.linalg.norm(cen).astype(s.dt)
        if right: A[i], A[i + 1] = iso, cen; s.put(('L', i + 1), s.grow(lo, iso, d[i], dm, i, 'L'))
        else: A[i], A[i + 1] = cen.T, iso.T; s.put(('R', i + 1), s.grow(ro, iso, d[i + 2], dm, i + 1, 'R'))
    def init_envs(s, center):
        """Tensors before `center` are left isometries, those after it right isometries."""
        s.put(('L', 0), s.edge()); s.put(('R', s.n), s.edge())
        for i in range(center): s.put(('L', i + 1), s.grow(s.get(('L', i)), s.A[i], s.d[i], s.d[i + 1], i, 'L'))
        for i in range(s.n - 1, center + 1, -1): s.put(('R', i), s.grow(s.get(('R', i + 1)), s.A[i].T, s.d[i + 1], s.d[i], i, 'R'))
    def sweep(s, chi, noise, hook=None, start=(0, True)):
        s.err = s.Smax = 0.; i, right = start; es = []
        if right:
            for k in range(i, s.n - 2): s.bond(k, chi, noise, True); es.append(s.E); hook and hook(k + 1, True)
            i = s.n - 2
        for k in range(i, -1, -1): s.bond(k, chi, noise, False); es.append(s.E); hook and hook(max(k - 1, 0), k == 0)
        return es[-1]

class _Locked:
    def __init__(s, it):
        import threading; s.it, s.l = it, threading.Lock()
    def __iter__(s): return s
    def __next__(s):
        with s.l: return next(s.it)

def save(D, out, meta):
    tmp = out + '/state.tmp.npz'; np.savez(tmp, d=np.array(D.d), **{f'A{i}': x for i, x in enumerate(D.A)}); os.replace(tmp, out + '/state.npz')
    json.dump(meta, open(out + '/meta.tmp', 'w')); os.replace(out + '/meta.tmp', out + '/meta.json')
def load(D, f):
    z = np.load(f); D.d = [tuple(map(int, x)) for x in z['d']]; D.A = [z[f'A{i}'].astype(D.dt) for i in range(D.n)]

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('L', type=int); ap.add_argument('h', type=float); ap.add_argument('schedule'); ap.add_argument('out')
    ap.add_argument('--threads', type=int, default=4); ap.add_argument('--lanczos', type=int, default=3); ap.add_argument('--dtype', default='f4')
    ap.add_argument('--disk'); ap.add_argument('--init'); ap.add_argument('--every', type=float, default=480)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    if a.disk: os.makedirs(a.disk, exist_ok=True)
    D = DMRG(a.L, a.h, {'f4': np.float32, 'f8': np.float64}[a.dtype], a.threads, a.lanczos, a.disk)
    meta = dict(L=a.L, h=a.h, sweeps=[], at=[0, True], code='z2ising')
    if os.path.exists(a.out + '/meta.json'): meta = json.load(open(a.out + '/meta.json')); load(D, a.out + '/state.npz')
    elif a.init: load(D, a.init)
    sched = [(int(c), float(m)) for c, m in (x.split(':') for x in a.schedule.split(','))]
    D.init_envs(meta['at'][0]); last = time.time()
    def hook(i, right):
        global last
        if time.time() - last > a.every: meta['at'] = [i, right]; save(D, a.out, meta); last = time.time()
    for k in range(len(meta['sweeps']), len(sched)):
        t0, c0 = time.time(), time.process_time(); chi, noise = sched[k]
        E = D.sweep(chi, noise, hook, tuple(meta['at']))
        r = dict(sweep=k, chi=max(sum(x) for x in D.d), noise=noise, E=E, e=E / D.n, trunc=D.err, Smax=D.Smax, wall=round(time.time() - t0, 1), cpu=round(time.process_time() - c0, 1), clock=time.strftime('%H:%M:%S'))
        meta['sweeps'].append(r); meta['at'] = [0, True]; print(json.dumps(r), flush=True); save(D, a.out, meta); last = time.time()
