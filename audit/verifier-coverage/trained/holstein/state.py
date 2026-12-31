"""One electron on a Holstein ring: psi(j, m) = sum_a A_a prod_i <m_i | coherent state f_a(i - j)>."""
import jax
import jax.numpy as jnp
from jax.scipy.special import gammaln

def build(inst):
    L = inst["n_sites"]
    def one(p, x):
        n, m = x[:L], x[L:].astype(jnp.float64)
        m = jnp.roll(m, -jnp.argmax(n)) if False else m[(jnp.arange(L) + jnp.argmax(n)) % L]
        f = p["f"]
        a = jnp.maximum(jnp.abs(f), 1e-30)
        l = jnp.sum(m * jnp.log(a) - 0.5 * f * f, 1) - 0.5 * jnp.sum(gammaln(m + 1))
        s = p["A"] * jnp.prod(jnp.where((f < 0) & (m % 2 == 1), -1.0, 1.0), 1)
        top = jnp.max(l)
        v = jnp.sum(s * jnp.exp(l - top))
        return top + jnp.log(jnp.abs(v)) + 1j * jnp.pi * (v < 0)
    return lambda p, x: jax.vmap(lambda y: one(p, y))(x)
