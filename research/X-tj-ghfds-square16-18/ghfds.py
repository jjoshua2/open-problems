import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)


def init_params(key, n, n_up, n_dn, nh, width, orb_up, orb_dn, scale=1e-2):
    k = jax.random.split(key, 8)
    nin = 3 * n
    p = {
        "orb_up": jnp.asarray(orb_up),          # (N, n_up)
        "orb_dn": jnp.asarray(orb_dn),
        "C_up": jnp.zeros((n, nh)),
        "C_dn": jnp.zeros((n, nh)),
        "W1": jax.random.normal(k[0], (nin, width)) / np.sqrt(nin),
        "b1": jnp.zeros((width,)),
        "W2": jax.random.normal(k[1], (width, width)) / np.sqrt(width),
        "b2": jnp.zeros((width,)),
        # output: for each spin, Nh x (Ns + Nh) lower block, added to [0, I]
        "W3": scale * jax.random.normal(k[2], (width, nh * (n_up + nh) + nh * (n_dn + nh))) / np.sqrt(width),
        "b3": jnp.zeros((nh * (n_up + nh) + nh * (n_dn + nh),)),
    }
    return p


def features(x, n):
    dn = x[..., :n]
    up = x[..., n:]
    hole = 1 - dn - up
    return jnp.concatenate([up, dn, hole], axis=-1).astype(jnp.float64)


def lower_blocks(p, x, n, n_up, n_dn, nh):
    f = features(x, n)
    h = jnp.tanh(f @ p["W1"] + p["b1"])
    h = jnp.tanh(h @ p["W2"] + p["b2"])
    o = h @ p["W3"] + p["b3"]
    a = nh * (n_up + nh)
    up = o[..., :a].reshape(*o.shape[:-1], nh, n_up + nh)
    dn = o[..., a:].reshape(*o.shape[:-1], nh, n_dn + nh)
    eye = jnp.eye(nh)
    up = up + jnp.concatenate([jnp.zeros((nh, n_up)), eye], axis=1)
    dn = dn + jnp.concatenate([jnp.zeros((nh, n_dn)), eye], axis=1)
    return up, dn


def _det_one(p, x, n, ns, nh, spin):
    occ = x[n:] if spin == "up" else x[:n]
    orb = p["orb_up"] if spin == "up" else p["orb_dn"]
    C = p["C_up"] if spin == "up" else p["C_dn"]
    idx = jnp.arange(n)
    key = jnp.where(occ > 0, n - idx, -1 - idx)
    order = jnp.argsort(-key)[:ns]
    top = jnp.concatenate([orb[order], C[order]], axis=1)       # (ns, ns+nh)
    return top


def logpsi_single(p, x, n, n_up, n_dn, nh):
    x = x.astype(jnp.int32)
    lup, ldn = lower_blocks(p, x, n, n_up, n_dn, nh)
    tu = _det_one(p, x, n, n_up, nh, "up")
    td = _det_one(p, x, n, n_dn, nh, "dn")
    Mu = jnp.concatenate([tu, lup], axis=0)
    Md = jnp.concatenate([td, ldn], axis=0)
    su, lu = jnp.linalg.slogdet(Mu)
    sd, ld = jnp.linalg.slogdet(Md)
    sgn = su * sd
    lp = lu + ld
    return lp + jnp.where(sgn < 0, 1j * jnp.pi, 0.0)


def make_logpsi(n, n_up, n_dn, nh):
    f = lambda p, x: logpsi_single(p, x, n, n_up, n_dn, nh)
    return f, jax.vmap(f, in_axes=(None, 0))
