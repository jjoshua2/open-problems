# Apache-2.0. patunz SJB (github.com/patunz/qmbl-heg2d @ 7ea9812) times explicit O(N^2) spin-resolved 3-body
# Jastrow exp(c3.F_spin3) times O(N^2) extension Jastrow exp(cext.F_ext) (xwidth + bounded bispec/quartic 4-body).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state as P, features_spin3 as FS, features_ext as FE
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')
FAMS = tuple(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ext_families.json'))))
def build(instance):
    base = P.build(instance); n_up, n_dn, L = P.geometry(instance); n = n_up + n_dn; rs = float(instance['params']['rs'])
    F, _ = FS.make(n, n_up, L, rs)
    G, _ = FE.make(n, L, rs, families=FAMS)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3']); ce = jnp.asarray(params['cext'])
        return s, l + jax.vmap(lambda y: c3 @ F(y) + ce @ G(y))(x)
    return apply_fn
