# SPDX-License-Identifier: Apache-2.0
"""Self-contained 2D Frontier Multi-AGP + Residual Triplet Pfaffian + learnable 4-step Euler ODE-flow
backflow (`ODE-flow + combined`) state for HEG2D/square_26_P_13_13_30.

Matches run_jsr_ode_combined_v2.py exactly: mode="combined", n_steps=4, scheme="euler", use_amp=False
(the ode_w_amp parameters are carried in the checkpoint but not used by the trained state).
"""
import os, sys
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import state_ode_smagp as ODE


def make_single(instance, xp=jnp):
    return ODE.make_single(instance, xp=xp, mode="combined", n_steps=4, scheme="euler", use_amp=False)


def build(instance):
    return ODE.build(instance, mode="combined", n_steps=4, scheme="euler", use_amp=False)
