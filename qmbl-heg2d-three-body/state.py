# HEG2D state: patunz Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0, unchanged in
# patunz_state.py) times an explicit three-body Jastrow exp(sum_a c3[a] S_a(R)) from features3.py (Apache-2.0).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features3 as F3
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')
def build(instance):
    base = P.build(instance); n_up, n_dn, L = P.geometry(instance); n = n_up + n_dn; rs = float(instance['params']['rs'])
    F, _ = F3.make(n, L, rs)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
