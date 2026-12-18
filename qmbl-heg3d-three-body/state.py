# HEG3D state: patunz Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e,
# Apache-2.0, unchanged in patunz_state3d.py) times an explicit O(N^2) spherical-harmonic three-body Jastrow
# exp(sum_a c3[a] S_a(R)) from features3d.py (Apache-2.0).
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import patunz_state3d as P, features3d as F3D
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')

def build(instance):
    base = P.build(instance)
    p = instance["params"]
    n = int(p["N_up"]) + int(p["N_dn"])
    rs = float(p["rs"])
    L = float((n * 4.0 * 3.141592653589793 / 3.0) ** (1.0 / 3.0) * rs)
    F, _ = F3D.make(n, L, rs)
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
