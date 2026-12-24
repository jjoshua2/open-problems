"""Metropolis moves for hydrogen: all-electron Gaussian moves, plus exchanges of an up and a down electron.

Gaussian moves alone turn the spin pattern over very slowly at long bonds, because two electrons must squeeze past each
other. The exchange picks a pair with probability w_ij / Z(x), w = exp(-(r_ij/r0)^2); the positions swap, r_ij stays,
and the acceptance carries Z(x)/Z(x')."""
import jax, jax.numpy as jnp


def logz(x, n, r0):
    r = x.reshape(-1, n, 3); d2 = jnp.sum((r[:, :n//2, None]-r[:, None, n//2:])**2, -1).reshape(len(x), -1)
    return -d2/r0**2


def step(f, n, r0, x, lp, key, size, swap):
    """One move for every walker: f(x) -> log|psi|; swap is a traced boolean."""
    k1, k2, k3 = jax.random.split(key, 3)
    lw = logz(x, n, r0); c = jax.random.categorical(k3, lw); i, j = c//(n-n//2), n//2+c % (n-n//2); b = jnp.arange(len(x))
    r = x.reshape(-1, n, 3); s = r.at[b, i].set(r[b, j]).at[b, j].set(r[b, i]).reshape(x.shape)
    y = jnp.where(swap, s, x+size*jax.random.normal(k1, x.shape, x.dtype))
    corr = jnp.where(swap, jax.nn.logsumexp(lw, -1)-jax.nn.logsumexp(logz(y, n, r0), -1), 0.)
    l2 = f(y); ok = jnp.log(jax.random.uniform(k2, lp.shape)) < 2*(l2-lp)+corr
    return jnp.where(ok[:, None], y, x), jnp.where(ok, l2, lp), jnp.mean(ok)
