# HEG2D state: patunz Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0, unchanged in
# patunz_state.py) times an explicit three-body Jastrow exp(sum_a c3[a] S_a(R)) from features3.py (Apache-2.0)
# and, when 'cext' is present in params, an O(N^2) extension Jastrow exp(sum_b cext[b] F_b(R)) from features_ext.py
# (cross-width 3-body + bounded bispectrum/quartic 4-body, Apache-2.0).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features3 as F3, features_ext as FE
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')
EXT_FAMS = ('xwidth', 'bispec', 'quartic')
def build(instance):
    base = P.build(instance); n_up, n_dn, L = P.geometry(instance); n = n_up + n_dn; rs = float(instance['params']['rs'])
    F, _ = F3.make(n, L, rs)
    G, _ = FE.make(n, L, rs, families=EXT_FAMS)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        if 'cext' in params:
            ce = jnp.asarray(params['cext'])
            return s, l + jax.vmap(lambda y: c3 @ F(y) + ce @ G(y))(x)
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
