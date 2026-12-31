"""One valence electron: psi = u(r) / r from the radial equation, as a quintic spline of log psi in sinh^-1(r / 0.3)."""
import jax.numpy as jnp


def build():
    def apply(p, x):
        r = jnp.sqrt(jnp.sum(x * x, axis=-1))
        s = r / 0.3
        t = jnp.log(s + jnp.sqrt(s * s + 1))
        h = p["h"][0]
        i = jnp.clip(jnp.floor(t / h).astype(int), 0, p["c"].shape[1] - 1)
        d = t - i * h
        out = 0.0
        for a in p["c"]:
            out = out * d + a[i]
        return out + 0j
    return apply
