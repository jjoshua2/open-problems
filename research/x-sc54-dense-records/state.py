# Smooth Slater-Jastrow-backflow state for the 3D electron gas (cube, Gamma, balanced closed shells), the front state of
# research/dress-3d/jstate3.py without the local-energy factor.  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   log|psi| = U(x) + log|det M(y)|
#   U     = sum_pairs [cusp R exp(-R^2) + sum_w u_w exp(-tau/w^2)] + shells of |rho_q|^2 (charge p, spin ps)
#           + cap(three-electron field: f0, shells fs, pair fg, vector fv, quadrupole ft),  R = sqrt(2 tau)
#   cusps   du/dr(0) = 1/2 (unlike), 1/4 (like) per bohr
#   y_i   = x_i + sum_j [sum_w h_w exp(-tau/w^2) grad tau + flow k sin k d_ij]
#   M_ij  = sum_q w_q cos q.(y_i - y_j) over occupied and three empty shells (weights orb)
# tau(d)  = sum_a (v + v^2/6 + 2 v^3/45)/k^2 with v = 1 - cos k d_a, k = 2 pi / L: periodic and smooth.
import os
import sys

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jstate3 as js  # noqa: E402

KEYS = ("u", "h", "p", "ps", "fg", "fv", "ft", "fs", "f0", "orb", "flow")


def build(instance):
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] != "sc" or p.get("twist", "Gamma") != "Gamma" or int(p["N_up"]) != int(p["N_dn"]):
        raise ValueError("this state is written for HEG3D, cubic cell, Gamma, equal spins")
    N = 2 * int(p["N_up"])
    C = js.Cell(N, float(p["rs"]), 10)

    def single(P, x):
        o = js.local(C, {k: P[k] for k in KEYS}, x.reshape(N, 3) / C.rs)
        return o["sign"], o["val"]

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda y: single(params, y))(x)

    return apply_fn
