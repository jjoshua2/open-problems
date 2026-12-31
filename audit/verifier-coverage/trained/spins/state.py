"""Haldane-Shastry state: psi = (-1)^(sum of up positions) prod_(i<j up) sin^2(pi (x_i - x_j) / N). Spins are +-1, N even and at
most 124. The number of up pairs at each distance comes from the bits of the row and of its rotations."""
import jax
import jax.numpy as jnp
import numpy as np

def build(inst):
    N = inst["n_sites"]; h = N // 2; mask = np.uint64((1 << h) - 1)
    r = np.arange(1, h, dtype=np.uint64)
    L = jnp.asarray(np.log(np.sin(np.pi * np.arange(1, h + 1) / N)))
    two = jnp.asarray(np.uint64(1) << np.arange(h, dtype=np.uint64))
    odd = np.uint64(sum(1 << i for i in range(1, h, 2))), np.uint64(sum(1 << i for i in range(h) if (i + h) % 2))
    pop = jax.lax.population_count
    def f(p, x):
        n = (x > 0).astype(jnp.uint64)
        a, b = n[:, :h] @ two, n[:, h:] @ two
        A, B = a[:, None], b[:, None]
        ra, rb = ((A << r) & mask) | (B >> (h - r)), ((B << r) & mask) | (A >> (h - r))
        c = jnp.concatenate([pop(A & ra) + pop(B & rb), pop(A & B)], 1).astype(jnp.float64)
        sign = (pop(a & odd[0]) + pop(b & odd[1])) % 2
        return p["power"] * (c @ L) + 1j * jnp.pi * sign
    return f
