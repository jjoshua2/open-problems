# HEG2D state: patunz SJB (Apache-2.0, patunz_state.py) x explicit 3-body Jastrow exp(c3.S3) (m>=1, features3.py)
# x O(N^2) extension Jastrow exp(cext.Fext) (features_ext.py: cross-width 3-body + bounded bispectrum/quartic 4-body).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features3 as F3, features_ext as FE
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')
FAMS = tuple(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ext_families.json'))))
def build(instance):
    base = P.build(instance); n_up, n_dn, L = P.geometry(instance); n = n_up + n_dn; rs = float(instance['params']['rs'])
    F, _ = F3.make(n, L, rs, ms=(1, 2, 3, 4, 6)); G, _ = FE.make(n, L, rs, families=FAMS)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3']); ce = jnp.asarray(params['cext'])
        return s, l + jax.vmap(lambda y: c3 @ F(y) + ce @ G(y))(x)
    return apply_fn
