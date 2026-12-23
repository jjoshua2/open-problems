"""Jastrow and small-network state of an open square Ising lattice for the QMBL verifier: --state jax:state.py:build --params FILE.npz
log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b_R) ],  u_R = log cosh(K x K filters of s around site R). See vmc.py."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, jax.numpy as jnp
from vmc import Model
def load_params(path):
    z = np.load(path); return {k: jnp.asarray(z[k], jnp.float64) for k in ('J', 'W', 'B', 'b', 'c', 'a')}
def build(inst):
    L = int(round(inst['n_sites'] ** .5)); cache = {}
    def apply_fn(p, x):
        F, G = p['B'].shape; K = int(round(p['W'].shape[0] ** .5))
        if K not in cache: cache[K] = Model(L, K, F, G)
        return cache[K].logpsi(p, x.astype(p['J'].dtype))
    return apply_fn
