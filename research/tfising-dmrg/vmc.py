#!/usr/bin/env python3
"""Variational Monte Carlo for the open square Ising model in the coupling basis: H = -sum zz - h sum x, positive state.

log psi(s) = 1/2 s.J.s + sum_R g(t_R),  t_R = K x K filter outputs around site R (F filters, odd in s),
g(t) = sum_a c_a softplus-type( B u(t) + b_R ), u = log cosh (even in s). J and the site biases b_R share the square's symmetry.
All 441 single-flip ratios of a sample cost one pass over K^2 positions a flip, so the local energy is cheap.
Optimised with stochastic reconfiguration in sample space; saves at least every few minutes and resumes."""
import argparse, json, os, sys, time, functools
import numpy as np, jax, jax.numpy as jnp
from jax import lax

def orbits(L):
    a = np.arange(L * L).reshape(L, L); g = []
    for t in (a, a.T):
        for k in range(4): g.append(np.rot90(t, k).ravel())
    return np.array(g)

class Model:
    def __init__(s, L, K, F, G):
        s.L, s.K, s.F, s.G, s.N = L, K, F, G, L * L; g = orbits(L); N = s.N
        s.site = np.unique(g.min(0), return_inverse=True)[1].astype(np.int32); s.nsite = s.site.max() + 1
        i, j = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
        key = np.min([np.minimum(p[i], p[j]) * N + np.maximum(p[i], p[j]) for p in g], 0)
        u, inv = np.unique(key, return_inverse=True); inv = inv.reshape(N, N); s.pair = inv.astype(np.int32); s.npair = len(u)
        s.offd = (1 - np.eye(N)).astype(np.float32)
        r = K // 2; x, y = np.divmod(np.arange(N), L); dx, dy = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'); dx, dy = dx.ravel(), dy.ravel()
        X, Y = x[:, None] + dx, y[:, None] + dy; ok = (X >= 0) & (X < L) & (Y >= 0) & (Y < L)
        s.nbr = np.where(ok, X * L + Y, N).astype(np.int32)        # nbr[i, k] = i + d_k, N = outside
        s.rev = (K * K - 1 - np.arange(K * K)).astype(np.int32)    # site i seen from R = i + d_k sits at offset -d_k
    def init(s, key):
        k = jax.random.split(key, 3); F, G = s.F, s.G
        return dict(J=jnp.zeros(s.npair, jnp.float32), W=.1 * jax.random.normal(k[0], (s.K ** 2, F), jnp.float32), B=.3 * jax.random.normal(k[1], (F, G), jnp.float32),
                    b=jnp.zeros((s.nsite, G), jnp.float32), c=.01 * jax.random.normal(k[2], (G,), jnp.float32), a=jnp.zeros(F, jnp.float32))
    def Jm(s, p): return p['J'][s.pair] * s.offd
    @staticmethod
    def u(t): t = jnp.abs(t); return t + jnp.log1p(jnp.exp(-2 * t)) - jnp.float32(np.log(2))
    def g(s, p, t, b):          # t (..., F), b (..., G)
        v = s.u(t); return v @ p['a'] + jnp.tanh(v @ p['B'] + b) @ p['c']
    def theta(s, p, x):         # x (..., N)
        y = jnp.concatenate([x, jnp.zeros_like(x[..., :1])], -1); return y[..., s.nbr] @ p['W']
    def logpsi(s, p, x):
        return .5 * jnp.einsum('...i,...i->...', x @ s.Jm(p), x) + s.g(p, s.theta(p, x), p['b'][s.site]).sum(-1) + (s.lc(x @ p['m'][s.site] + (jnp.tanh(s.theta(p, x)) @ p['d']).sum(-1)) if 'd' in p else 0.)
    @staticmethod
    def lc(t): t = jnp.abs(t); return t + jnp.log1p(jnp.exp(-2 * t))      # logpsi alone knows the odd part (m, d); the optimiser is vmcc.py
    def cache(s, p, x):
        t = s.theta(p, x); return t, s.g(p, t, p['b'][s.site]), x @ s.Jm(p)
    def dflip(s, p, x, t, g0, jx, i):       # one sample; change of log psi when site i flips (i scalar)
        R = s.nbr[i] if isinstance(i, int) else jnp.asarray(s.nbr)[i]; ok = R < s.N; Rc = jnp.where(ok, R, 0)
        tn = t[Rc] - 2 * x[i] * p['W'][s.rev]; gn = s.g(p, tn, p['b'][jnp.asarray(s.site)[Rc]])
        return -2 * x[i] * jx[i] + jnp.sum(jnp.where(ok, gn - g0[Rc], 0.)), tn, gn, R
    def allflips(s, p, x):      # x (n, N) -> (n, N)
        t, g0, jx = s.cache(p, x); R = s.nbr; ok = R < s.N; Rc = np.where(ok, R, 0)
        def blk(ii):            # a block of sites
            r, o = jnp.asarray(Rc)[ii], jnp.asarray(ok)[ii]
            tn = t[:, r] - 2 * x[:, ii][:, :, None, None] * p['W'][s.rev]
            gn = s.g(p, tn, p['b'][jnp.asarray(s.site)[r]]); return jnp.sum(jnp.where(o, gn - g0[:, r], 0.), -1)
        d = lax.map(blk, jnp.arange(s.N).reshape(-1, s.L)); return -2 * x * jx + jnp.moveaxis(d, 0, 1).reshape(x.shape[0], -1)

def edges(L):
    a = np.arange(L * L).reshape(L, L); return np.concatenate([np.stack([a[1:].ravel(), a[:-1].ravel()], 1), np.stack([a[:, 1:].ravel(), a[:, :-1].ravel()], 1)])

def make(M, h):
    ed = edges(M.L); N = M.N
    @jax.jit
    def eloc(p, x):
        zz = jnp.sum(x[:, ed[:, 0]] * x[:, ed[:, 1]], 1); return -zz - h * jnp.sum(jnp.exp(M.allflips(p, x)), 1)
    @functools.partial(jax.jit, static_argnums=3)
    def sweep(p, x, key, ns):   # ns sweeps over random sites, all chains at once
        t, g0, jx = M.cache(p, x); J = M.Jm(p)
        def step(c, k):
            x, t, g0, jx = c; k1, k2 = jax.random.split(k); C = x.shape[0]
            i = jax.random.randint(k1, (C,), 0, N); d, tn, gn, R = jax.vmap(lambda *a: M.dflip(p, *a))(x, t, g0, jx, i)
            acc = jnp.log(jax.random.uniform(k2, (C,), jnp.float32, 1e-30)) < 2 * d; I = jnp.arange(C)
            R = jnp.where(acc[:, None], R, N)
            t = t.at[I[:, None], R].set(tn, mode='drop'); g0 = g0.at[I[:, None], R].set(gn, mode='drop')
            xi = x[I, i]; jx = jx - jnp.where(acc, 2 * xi, 0.)[:, None] * J[i]; x = x.at[I, i].set(jnp.where(acc, -xi, xi)); return (x, t, g0, jx), acc.mean()
        c, a = lax.scan(step, (x, t, g0, jx), jax.random.split(key, ns * N)); return c[0], a.mean()
    @jax.jit
    def grads(p, x):
        def one(z): 
            g = jax.grad(lambda q: M.logpsi(q, z))(p); return jnp.concatenate([v.ravel() for v in jax.tree.leaves(g)])
        return lax.map(one, x, batch_size=64)
    return eloc, sweep, grads

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('L', type=int); ap.add_argument('h', type=float); ap.add_argument('out')
    ap.add_argument('--K', type=int, default=7); ap.add_argument('--F', type=int, default=16); ap.add_argument('--G', type=int, default=16)
    ap.add_argument('--chains', type=int, default=1024); ap.add_argument('--per', type=int, default=2); ap.add_argument('--gap', type=int, default=1)
    ap.add_argument('--steps', type=int, default=300); ap.add_argument('--lr', type=float, default=.05); ap.add_argument('--lr-end', type=float, default=.01); ap.add_argument('--diag', type=float, default=1e-3)
    ap.add_argument('--eval', type=int, default=0); ap.add_argument('--init'); ap.add_argument('--seed', type=int, default=0); a = ap.parse_args()
    M = Model(a.L, a.K, a.F, a.G); eloc, sweep, grads = make(M, a.h); key = jax.random.PRNGKey(a.seed); os.makedirs(a.out, exist_ok=True); f = a.out + '/vmc.npz'
    p = M.init(key); k0 = 0; x = jnp.where(jax.random.bernoulli(key, .5, (a.chains, 1)), 1., -1.) * jnp.where(jax.random.bernoulli(key, .8, (a.chains, M.N)), 1., -1.); x = x.astype(jnp.float32)
    if a.init and not os.path.exists(f): z = np.load(a.init); p = {k: jnp.asarray(z[k]) for k in p}
    if os.path.exists(f):
        z = np.load(f); p = {k: jnp.asarray(z[k]) for k in p}; k0 = int(z['step']); x = jnp.asarray(z['x']) if z['x'].shape == x.shape else x
    leaves, td = jax.tree.flatten(p); sz = np.cumsum([l.size for l in leaves])[:-1]; print('parameters', sum(l.size for l in leaves), [(k, v.size) for k, v in p.items()], flush=True)
    key = jax.random.PRNGKey(1000 + k0 + a.seed); key, k = jax.random.split(key); x, _ = sweep(p, x, k, 20)
    @jax.jit
    def solve(O, e, lam):
        n = O.shape[0]; O = (O - O.mean(0)) / n ** .5; e = (e - e.mean()) / n ** .5; T = O @ O.T; return O.T @ jnp.linalg.solve(T + lam * jnp.trace(T) / n * jnp.eye(n) + 1e-6 * jnp.eye(n), e)
    t0 = last = time.time(); hist = []
    for s in range(k0, a.steps):
        xs, es = [], []
        for _ in range(a.per): key, k = jax.random.split(key); x, acc = sweep(p, x, k, a.gap); xs.append(x)
        X = jnp.concatenate(xs); E = jnp.concatenate([eloc(p, X[i:i + 256]) for i in range(0, len(X), 256)]); m = float(jnp.median(E)); E = jnp.clip(E, m - 8 * E.std(), m + 8 * E.std())
        O = grads(p, X); lr = a.lr_end + (a.lr - a.lr_end) * .5 * (1 + np.cos(np.pi * s / a.steps)); d = solve(O, E, a.diag)
        nr = float(jnp.linalg.norm(O @ d - (O @ d).mean()) / len(X) ** .5); sc = min(1., .3 / max(lr * nr, 1e-9))
        new = [l - lr * sc * q.reshape(l.shape) for l, q in zip(jax.tree.leaves(p), jnp.split(d, sz))]; p = jax.tree.unflatten(td, new)
        hist.append((float(E.mean()), float(E.var())))
        if s % 10 == 9 or s == a.steps - 1:
            q = np.array(hist[-10:]); print(f'{s+1} E {q[:,0].mean():.5f} +- {(q[:,1].mean()/len(X)/len(q))**.5:.5f} var {q[:,1].mean():.4f} acc {float(acc):.2f} step {nr:.2f} t {time.time()-t0:.0f}', flush=True)
        if time.time() - last > 240 or s == a.steps - 1:
            np.savez(a.out + '/tmp.npz', step=s + 1, x=np.asarray(x), L=a.L, h=a.h, K=a.K, **{k: np.asarray(v) for k, v in p.items()}); os.replace(a.out + '/tmp.npz', f); last = time.time()
    if a.eval:
        x, _ = sweep(p, x, key, 50); E = []
        for r in range(a.eval): key, k = jax.random.split(key); x, _ = sweep(p, x, k, 5); E.append(np.concatenate([np.asarray(eloc(p, x[i:i + 256]), float) for i in range(0, len(x), 256)]))
        E = np.array(E); c = E.mean(0); print(f'eval E {E.mean():.5f} +- {c.std() / len(c) ** .5:.5f} per site {E.mean() / M.N:.7f} var {E.var():.5f} n {E.size}', flush=True)
if __name__ == '__main__': main()
