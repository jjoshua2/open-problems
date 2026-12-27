"""Jastrow and small-network state of a periodic square Ising lattice for the QMBL verifier: --state jax:state_p.py:build --params FILE.npz
log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b) ] + log 2 cosh( m sum s + sum_R d.tanh(t_R) ),
t_R = K x K filters of s around site R (wrapped), u_R = log cosh(t_R), J by displacement. See vmcc.py (class Geo, torus)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, jax, jax.numpy as jnp
KEYS = ('J', 'W', 'B', 'b', 'c', 'a', 'm', 'd')
def load_params(path): z = np.load(path); return {k: jnp.asarray(z[k], jnp.float64) for k in KEYS}
def tables(L, K):
    N = L * L; x, y = np.divmod(np.arange(N), L); f = lambda a: np.minimum(np.abs(a[:, None] - a), L - np.abs(a[:, None] - a)); dx, dy = f(x), f(y)
    pair = np.unique(np.minimum(dx, dy) * L + np.maximum(dx, dy), return_inverse=True)[1].reshape(N, N); r = np.arange(K) - K // 2; ex, ey = (q.ravel() for q in np.meshgrid(r, r, indexing='ij'))
    return pair, ((x[:, None] + ex) % L) * L + (y[:, None] + ey) % L, 1. - np.eye(N)
def lc(t): t = jnp.abs(t); return t + jnp.log1p(jnp.exp(-2 * t))
def build(inst):
    assert inst['boundary'] == 'P'; L = int(round(inst['n_sites'] ** .5)); T = {}
    def apply_fn(p, x):
        K = int(round(p['W'].shape[0] ** .5)); T.setdefault(K, tables(L, K)); pair, nbr, off = T[K]; x = x.astype(p['J'].dtype)
        t = x[..., nbr] @ p['W']; u = lc(t) - np.log(2.); g = u @ p['a'] + jnp.tanh(u @ p['B'] + p['b'][0]) @ p['c']
        return .5 * jnp.einsum('...i,...i->...', x @ (p['J'][pair] * off), x) + g.sum(-1) + lc(p['m'][0] * x.sum(-1) + (jnp.tanh(t) @ p['d']).sum(-1))
    return apply_fn
