"""Verifier state (jax adapter): polarized bcc 27e Slater-Jastrow-backflow, rs read from params file.
Input x: (batch, 81) positions in bohr. Returns complex128 log psi."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bcc27 as b
import jax, jax.numpy as jnp

def build(instance=None):
    rs = float(instance["params"]["rs"]) if instance is not None else float(os.environ.get("RS", 30))
    C = b.Cell(rs)
    def apply_fn(params, x):
        P = {k: jnp.asarray(v, float) for k, v in params.items()}
        xs = jnp.asarray(x, jnp.float64).reshape(-1, b.N, 3) / rs
        return jax.vmap(lambda z: b.logpsi(C, P, z))(xs)
    return apply_fn
