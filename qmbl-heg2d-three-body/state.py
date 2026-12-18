# HEG2D state: patunz SJB (Apache-2.0, patunz_state.py) x explicit m>=1 3-body Jastrow exp(c3.S3) (features3.py).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features3 as F3
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')
MS = (1, 2, 3, 4, 6)
def build(instance):
    base = P.build(instance); n_up, n_dn, L = P.geometry(instance); n = n_up + n_dn; rs = float(instance['params']['rs'])
    F, _ = F3.make(n, L, rs, ms=MS)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
