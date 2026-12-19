"""Slater determinant x scalar Gutzwiller lattice state (jax).

log psi(x) = log det Phi[x_up] + log det Phi[x_dn] - g sum_i n_up(i) n_down(i)

Configuration convention follows the verifier's SpinOrbitalFermions ordering as used by
lattice_gutzwiller.py: x[:, :n] down occupations, x[:, n:] up occupations. Occupied-site
indices per spin are taken in increasing order (canonical fermionic order), so the submatrix
determinants carry the correct fermionic sign structure. Checkpoint npz: phi (n x nf), scalar g.
"""
import numpy as np
import jax.numpy as jnp


def build(instance):
    n = int(instance["n_sites"])

    def apply_fn(params, x):
        x = jnp.asarray(x)
        nd = x[:, :n]
        nu = x[:, n:]
        phi = jnp.asarray(params["phi"])          # (n, nf) real
        g = jnp.asarray(params["g"], dtype=jnp.float64)

        def det_sign(occ):
            # indices of occupied sites, zero-padded; count electrons
            idx = jnp.argsort(1 - occ, stable=True)    # occupied sites first (descending occupancy)
            nf = jnp.asarray(params["phi"]).shape[1]
            rows = idx[:nf]                             # first nf indices = the occupied sites
            sub = phi[rows]                             # (nf, nf)
            sign, logabs = jnp.linalg.slogdet(sub)
            return logabs + jnp.log(sign + 0j)

        # vmap over batch
        ld_up = jax_det_batch(nu, phi)
        ld_dn = jax_det_batch(nd, phi)
        gutz = -g * jnp.sum(nd * nu, axis=1)
        return (ld_up + ld_dn).astype(jnp.complex128) + gutz.astype(jnp.complex128)

    return apply_fn


def jax_det_batch(occ, phi):
    nf = phi.shape[1]

    def one(o):
        idx = jnp.argsort(1 - o, stable=True)[:nf]
        sub = phi[idx]
        sign, logabs = jnp.linalg.slogdet(sub.astype(jnp.complex128))
        return logabs + jnp.log(sign)

    import jax
    return jax.vmap(one)(occ)


def load_params(path):
    z = np.load(path)
    return {"phi": jnp.asarray(z["phi"]), "g": jnp.asarray(z["g"])}
