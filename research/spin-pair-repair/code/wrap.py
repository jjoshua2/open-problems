"""Wrap a packaged state with the spin pair-factor correction: returns f_theta(par, x_flat_bohr) like the original."""
import jax, jax.numpy as jnp, feats as FT
def wrap(f, n, rs, theta, n_spin_shells=4):
    feats, names = FT.make_feats(n, rs, n_spin_shells)
    th = jnp.asarray(theta)
    def g(par, x):
        s, l = f(par, x)
        return s, l + jax.vmap(lambda y: th @ feats(y))(x)
    return g
