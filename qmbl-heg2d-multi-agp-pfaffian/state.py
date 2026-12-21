# SPDX-License-Identifier: Apache-2.0
"""Self-contained 2D Frontier Multi-AGP + Residual Triplet Pfaffian (`combined`) state for HEG2D/square_26_P_13_13_30."""
import os, sys
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import state_s_magp_pf as SMP


def make_single(instance, xp=jnp):
    return SMP.make_single(instance, xp=xp, mode="combined")


def build(instance):
    return SMP.build(instance, mode="combined")
