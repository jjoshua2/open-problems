"""Stretched hydrogen chain: free-atom 1s determinants (simple limit state).

Psi(x) = det_up[exp(-zeta |r_i - R_a|)] det_down[exp(-zeta |r_i - R_b|)]
         * exp(sum_{i<j} a exp(-r_ij / L))

Up electrons (first N_up rows of x, verifier convention) carry 1s orbitals on
the even sites, down electrons on the odd sites (alternating spins, matching
the verifier's starts). Protons at (0, 0, I*R), I = 0..N-1, R in bohr.
zeta = 1 (free hydrogen 1s); a = 0 except the 4-atom rows (a = -0.8, L = 1.5,
a small pair/polarization factor). Params (npz): zeta, a, L, N, R (float64
scalars; N and R record the instance the checkpoint belongs to).

This is deliberately the simple free-atom limit, not a discovery: at
R = 10-15 bohr the atoms are nearly free and -0.5 Ha/atom already sits below
the listed FermiNet values. Prepared by Muse (AI) at the account owner's
direction. Apache-2.0.
"""
import jax
import jax.numpy as jnp


def build(instance):
    n = int(instance["n_sites"])
    p = instance["params"]
    n_up = int(p.get("N_up", (n + 1) // 2))
    n_dn = int(p.get("N_dn", n - n_up))
    R = float(p["R"])
    sites = jnp.zeros((n, 3), dtype=jnp.float64).at[:, 2].set(
        jnp.arange(n, dtype=jnp.float64) * R)
    up_sites = sites[0::2]    # even sites
    dn_sites = sites[1::2]    # odd sites
    iu = jnp.triu_indices(n, 1)

    def one(params, xi):
        zeta = params["zeta"]
        a = params["a"]
        L = params["L"]
        r = xi.reshape(n, 3)
        logabs = jnp.zeros((), dtype=jnp.float64)
        sign = jnp.ones((), dtype=jnp.float64)
        for elec, orb in ((r[:n_up], up_sites), (r[n_up:n_up + n_dn], dn_sites)):
            d = elec[:, None, :] - orb[None, :, :]
            dist = jnp.sqrt(jnp.sum(d * d, axis=-1))
            s, la = jnp.linalg.slogdet(jnp.exp(-zeta * dist))
            sign = sign * s
            logabs = logabs + la
        pair = r[iu[0]] - r[iu[1]]
        r_ij = jnp.sqrt(jnp.sum(pair * pair, axis=-1))
        logabs = logabs + jnp.sum(a * jnp.exp(-r_ij / L))
        return logabs + jnp.where(sign < 0, 1j * jnp.pi, 0.0)

    def apply_fn(params, x):
        return jax.vmap(lambda xi: one(params, xi))(x.astype(jnp.float64))

    return apply_fn
