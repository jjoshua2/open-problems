"""A product of full-CI vectors of tiles of orbitals: psi = prod_T c[up string of T, down string of T]. One tile is an ordinary CI vector.
Rows: the down orbitals first, then the up ones. Every tile holds the same number of electrons, so joining tiles gives no sign that varies.
Configurations with other numbers in a tile get exp(-40) and less, which only leads a chain that starts there back."""
import itertools
import jax.numpy as jnp
import numpy as np
import json, os

def build(inst):
    m, nu, nd = (int(v) for v in np.load(os.environ["GB_STATE"])["shape"])
    def table(k):
        ix = np.zeros(2 ** min(m, 24), np.int32)
        # pyscf's order of strings: increasing binary value
        s = sorted(sum(1 << o for o in c) for c in itertools.combinations(range(m), k))
        ix[s] = np.arange(len(s))
        return jnp.asarray(ix)
    tu, td, two = table(nu), table(nd), jnp.asarray(1 << np.arange(m))
    def f(p, x):
        B = x.shape[0]
        n = x.astype(jnp.int64).reshape(B, 2, -1, m)
        k = n.sum(-1)
        off = jnp.abs(k[:, 0] - nd) + jnp.abs(k[:, 1] - nu)
        s = n @ two
        c = p["c"][tu[s[:, 1]], td[s[:, 0]]]
        l = jnp.where(off > 0, -40.0 - 10 * off, jnp.log(jnp.maximum(jnp.abs(c), 1e-17)))
        return l.sum(1) + 1j * jnp.pi * jnp.sum((off == 0) & (c < 0), 1)
    return f
