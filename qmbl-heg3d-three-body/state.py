# HEG3D state: patunz Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e,
# Apache-2.0, unchanged in patunz_state3d.py) times an explicit O(N^2) spherical-harmonic three-body Jastrow
# exp(sum_a c3[a] S_a(R)).
# Spin-blind states (12 features, features3d.py) are unchanged. If params carry spin_resolved = True, c3 holds the
# 36 hierarchical spin-resolved features [S_blind, S_diff1, S_diff2] of features3d_spin.py (Apache-2.0):
#   S_blind = S_pp + S_aa + S_pa,  S_diff1 = S_pp - S_aa,  S_diff2 = S_pp + S_aa - S_pa.
# The feature set (ls, w_frac, r0_frac) is read from params.npz when present, else the module defaults.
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
    n_up = int(p["N_up"])
    n = n_up + int(p["N_dn"])
    rs = float(p["rs"])
    L = float((n * 4.0 * 3.141592653589793 / 3.0) ** (1.0 / 3.0) * rs)
    cache = {}
    def feat(params):
        ls = tuple(int(v) for v in np.asarray(params['ls'])) if 'ls' in params else F3D.LS
        wf = tuple(float(v) for v in np.asarray(params['w_frac'])) if 'w_frac' in params else F3D.W_FRAC
        r0 = float(np.asarray(params['r0_frac'])) if 'r0_frac' in params else F3D.R0_FRAC
        sr = bool(np.asarray(params['spin_resolved'])) if 'spin_resolved' in params else False
        key = (ls, wf, r0, sr)
        if key not in cache:
            if sr:
                import features3d_spin as F3S
                cache[key] = F3S.make(n, n_up, L, rs, ls=ls, w_frac=wf, r0_frac=r0, spin_resolved=True)[0]
            else:
                cache[key] = F3D.make(n, L, rs, ls=ls, w_frac=wf, r0_frac=r0)[0]
        return cache[key]
    def apply_fn(params, x):
        s, l = base({k: params[k] for k in KEYS}, x)
        c3 = jnp.asarray(params['c3'])
        F = feat(params)
        return s, l + jax.vmap(lambda y: c3 @ F(y))(x)
    return apply_fn
