"""Exact ground-state table for small TFIsing chains. Flax module, log psi lookup."""
import json
import numpy as np
import jax
import jax.numpy as jnp
import flax.linen as nn

jax.config.update("jax_enable_x64", True)


class TFIMTable(nn.Module):
    n: int

    @nn.compact
    def __call__(self, x):
        table = self.param("logpsi", nn.initializers.zeros, (1 << self.n,), jnp.float64)
        x = jnp.asarray(x, dtype=jnp.float64)
        single = x.ndim == 1
        if single:
            x = x[None, :]
        bits = (x < 0).astype(jnp.int32)  # -1 -> 1, +1 -> 0
        idx = jnp.zeros((x.shape[0],), dtype=jnp.int32)
        for i in range(self.n):
            idx = idx | (bits[:, i] << i)
        out = table[idx].astype(jnp.complex128)
        return out[0] if single else out


def build_model(inst: dict):
    return TFIMTable(n=int(inst["n_sites"]))
