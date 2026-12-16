# SPDX-License-Identifier: Apache-2.0
# Extended SJB state (state_ext_lean.py, the memory-lean form of state_ext.py) times the neural Jastrow of nj.py, for QMBL's verifier, any N_up, N_dn, rs.
# Generalises research/heg2d-rs50/neural/state_neural.py (jjoshua2/open-problems, Apache-2.0; N = 26 there).
# Extra parameters: nn_w (12, H), nn_b (H,), nn_a (H,). Contract: build(instance) -> apply_fn(params, x), x (batch, 2N)
# in bohr, the N_up spin-up electrons first; returns (sign, log|psi|).
import importlib.util
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
spec = importlib.util.spec_from_file_location('qmbl_sjb_base', Path(__file__).with_name('state_ext_lean.py'))
base = importlib.util.module_from_spec(spec); spec.loader.exec_module(base)


def build(instance):
    old = base.build(instance); pr = instance['params']; nu = int(pr['N_up']); n = nu + int(pr['N_dn'])
    L = float(np.sqrt(n * np.pi) * float(pr['rs']))
    centers = jnp.asarray([.18, .55, 1.05, 1.8, 3., 5.]); widths = jnp.asarray([.23, .34, .50, .75, 1.1, 1.6])
    spin = jnp.arange(n) < nu; same = spin[:, None] == spin[None, :]; off = ~jnp.eye(n, dtype=bool)

    def correction(p, x):
        x = x.reshape(n, 2) / L; d = x[:, None, :] - x[None, :, :]; s = n * jnp.sum(jnp.sin(jnp.pi * d) ** 2, axis=-1) / jnp.pi ** 2
        f = .5 * jnp.exp(-.5 * ((s[..., None] - centers) / widths) ** 2)
        q = jnp.concatenate((jnp.sum(jnp.where((same & off)[..., None], f, 0.), axis=1),
                             jnp.sum(jnp.where((~same & off)[..., None], f, 0.), axis=1)), axis=1)
        return jnp.sum(jnp.tanh(q @ p['nn_w'] + p['nn_b']) @ p['nn_a'])

    def fn(p, x):
        s, l = old(p, x)
        return s, l + jax.vmap(lambda y: correction(p, y))(x)
    return fn
