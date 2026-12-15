# SPDX-License-Identifier: Apache-2.0
"""JAX adapter for the density modes applied to a frozen box state."""
import jax.numpy as j
import numpy as np
import state_learned
from modes import L, N, ORBITS, WAVES


def build(instance):
    base = state_learned.build(instance)
    # Pad short products with the multiplicative identity at the final index.
    indices = np.stack([np.pad(o, ((0, 0), (0, 4-o.shape[1])), constant_values=len(WAVES))
                        for o in ORBITS])

    def apply(p, x):
        sign, log = base(p, x)
        phase = (x.reshape(-1, N, 2)/L) @ j.asarray(2*np.pi*WAVES.T)
        rho = j.exp(1j*phase).sum(1)/j.sqrt(float(N))
        rho = j.concatenate([rho, j.ones_like(rho[:, :1])], axis=1)
        features = j.real(j.prod(rho[:, indices], axis=-1)).mean(axis=-1)
        return sign, log+features@p["modes"]

    return apply
