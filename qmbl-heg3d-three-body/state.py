# HEG3D state: patunz Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e,
# Apache-2.0, unchanged in patunz_state3d.py) times an explicit O(N^2) spherical-harmonic three-body Jastrow
# exp(sum_a c3[a] S_a(R)) from features3d.py (Apache-2.0).
# The feature set (ls, w_frac, r0_frac) is read from params.npz when present, else the features3d.py defaults.
# Prepared by an AI system (Grok Bot), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import jax, jax.numpy as jnp
import patunz_state3d as P, features3d as F3D
KEYS = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p')

def build(instance):
    base = P.build(instance)
    p = instance["params"]
    n = int(p["N_up"]) + int(p["N_dn"])
    rs = float(p["rs"])
    L = float((n * 4.0 * 3.141592653589793 / 3.0) ** (1.0 / 3.0) * rs)
    cache = {}
    def feat(params):
        ls = tuple(int(v) for v in np.asarray(params['ls'])) if 'ls' in params else F3D.LS
        wf = tuple(float(v) for v in np.asarray(params['w_frac'])) if 'w_frac' in params else F3D.W_FRAC
        r0 = float(np.asarray(params['r0_frac'])) if 'r0_frac' in params else F3D.R0_FRAC
        key = (ls, wf, r0)
        if key not in cache:
            cache[key] = F3D.make(n, L, rs, ls=ls, w_frac=wf, r0_frac=r0)[0]
        return cache[key]
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        F = feat(params)
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
