"""P200 real singlet amplitudes. QMBL state spec jax:state.py:build."""

import math

import jax
import jax.numpy as jnp


def build(instance):
    if instance["instance_id"] != "Hchain/chain_102_O_R1_sto6g":
        raise ValueError("Parameters are specific to H102 at one bohr")
    return logpsi


def logpsi(params, x):
    # The QMBL JAX adapter flattens arbitrary leading dimensions.
    if x.ndim != 2 or x.shape[1] != 204 or params["values"].dtype != jnp.float64:
        raise ValueError("Expected rows of 204 occupations and float64 coefficients")
    tables, values = params["lookup"], params["values"]
    dn, up = jnp.split(x.astype(jnp.int32), 2, axis=1)
    charge, z = up + dn, up - dn
    left_n = jnp.cumsum(charge, axis=1) - charge
    left_z = jnp.cumsum(z, axis=1) - z
    nq, nz = left_n - jnp.arange(102) + 4, left_z + 4
    inside = (0 <= nq) & (nq < 9) & (0 <= nz) & (nz < 9)
    desc = tables[jnp.arange(102), nq.clip(0, 8), nz.clip(0, 8), up + 2 * dn]
    desc = jnp.where(inside[..., None], desc, 0)
    # Change occupied creation-operator order up0,dn0,up1,dn1,... to
    # dn0,...,dn101,up0,...,up101. Count crossings including same-site pairs.
    odd = (dn * jnp.cumsum(up, axis=1)).sum(axis=1) % 2
    width = 62
    lane = jnp.arange(width)

    def advance(carry, meta):
        vector, logsize = carry
        offset, nr, nc = (meta[:, i, None, None] for i in range(3))
        rows, cols = lane[:, None], lane[None, :]
        exists = (rows < nr) & (cols < nc)
        pos = jnp.where(exists, offset + rows * nc + cols, 0)
        matrix = jnp.where(exists, values[pos], 0.0)
        vector = (vector[:, :, None] * matrix).sum(axis=1)
        scale = jnp.max(jnp.abs(vector), axis=1)
        scale = jnp.where(scale > 0, scale, 1.0)
        return (vector / scale[:, None], logsize + jnp.log(scale)), None

    unit = jnp.zeros((x.shape[0], width), dtype=values.dtype).at[:, 0].set(1.0)
    (final, growth), _ = jax.lax.scan(advance, (unit, unit[:, 1]), desc.swapaxes(0, 1))
    amp = final[:, 0] * (1 - 2 * odd)
    # An absent sector stays an exact zero. No artificial tails on unsupported starts.
    return jax.lax.complex(growth + jnp.log(jnp.abs(amp)), jnp.pi * (amp < 0))


def build_bridge(instance):
    """Separate trial with an imaginary spin-singlet component."""
    build(instance)
    return bridge


def bridge(params, x):
    base = logpsi(params, x)
    dn, up = jnp.split(x.astype(jnp.int32), 2, axis=1)
    single = (dn + up) == 1
    odd_rank = jnp.cumsum(single, axis=1) % 2 == 1
    k = (single & odd_rank & (dn == 1)).sum(axis=1)
    m = single.sum(axis=1) // 2
    q = jnp.cumsum(dn + up - 1, axis=1)
    odd = (dn * jnp.cumsum(up, axis=1)).sum(axis=1) % 2
    fac = jnp.array([math.lgamma(i + 1) for i in range(52)], dtype=jnp.float64)
    raw = 0.125 * (q * q).sum(axis=1)
    penalty = raw / (1 + raw / 128)
    logb = -250 * math.log(2) - (fac[m] - fac[k] - fac[m - k]) - penalty
    scale = jnp.maximum(logb, base.real)
    real = jnp.where(base.imag > 0, -1, 1) * jnp.exp(base.real - scale)
    imag = (1 - 2 * ((k + odd) % 2)) * jnp.exp(logb - scale)
    return jax.lax.complex(
        scale + 0.5 * jnp.log(real**2 + imag**2), jnp.arctan2(imag, real)
    )
