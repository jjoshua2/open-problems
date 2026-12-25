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


def outer(f, n, x, lp, key):
    """One long move of a single electron, usually the one farthest from the axis of the chain (z): its distance rho from
    the axis is scaled, it turns around the axis and slides along it. Electron i is picked with probability w_i / sum w,
    w = rho^4 + 1/2; the acceptance carries that and the volume factor (rho'/rho)^2."""
    k1, k2, k3, k4 = jax.random.split(key, 4); W = len(x); b = jnp.arange(W); r = x.reshape(-1, n, 3)
    lw = lambda q: jnp.log((q[..., 0]**2+q[..., 1]**2)**2+.5)
    i = jax.random.categorical(k1, lw(r)); u = r[b, i]; h = jax.random.normal(k2, (W, 3), x.dtype); s = .5*h[:, 0]
    big = jax.random.uniform(k4, (W,)) < .5; t = jnp.where(big, 1.5, .4)*h[:, 1]
    co, si, e = jnp.cos(t), jnp.sin(t), jnp.exp(s)
    v = jnp.stack([e*(co*u[:, 0]-si*u[:, 1]), e*(si*u[:, 0]+co*u[:, 1]), u[:, 2]+jnp.where(big, 3., .7)*h[:, 2]], -1)
    q = r.at[b, i].set(v); y = q.reshape(x.shape); a, c = lw(r), lw(q)
    corr = 2*s + (c[b, i]-jax.nn.logsumexp(c, -1))-(a[b, i]-jax.nn.logsumexp(a, -1))
    l2 = f(y); ok = jnp.log(jax.random.uniform(k3, lp.shape)) < 2*(l2-lp)+corr
    return jnp.where(ok[:, None], y, x), jnp.where(ok, l2, lp), jnp.mean(ok)
