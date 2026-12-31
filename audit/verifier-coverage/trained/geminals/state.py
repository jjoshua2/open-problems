"""Two or more strongly orthogonal singlet geminals (APSG) in the verifier's Loewdin orbitals.

log psi of N_up = N_dn = K electron pairs: psi = sum over permutations P, Q of sign(P) sign(Q) prod_k G_k[up_P(k), dn_Q(k)].
The geminals live in disjoint subspaces, so the energy is known in closed form (make.py)."""
from itertools import permutations

import flax.linen as nn
import jax.numpy as jnp
import numpy as np


class Geminals(nn.Module):
    n: int
    k: int

    @nn.compact
    def __call__(self, x):
        G = self.param("G", nn.initializers.zeros, (self.k, self.n, self.n), jnp.float64)
        occ = x > 0.5
        def first(o):                                    # the k occupied orbitals in order
            c = jnp.cumsum(o.astype(jnp.int8), -1)
            return jnp.stack([jnp.argmax(c == m + 1, -1) for m in range(self.k)], -1)
        dn, up = first(occ[..., :self.n]), first(occ[..., self.n:])
        g = G[:, up[..., :, None], dn[..., None, :]]                                                   # (k, ..., k ups, k dns)
        psi = 0.0
        for q in permutations(range(self.k)):                # geminal m holds electrons p[m], q[m]; fix the order of the geminals by p
            for p in permutations(range(self.k)):
                s = np.linalg.det(np.eye(self.k)[list(p)]) * np.linalg.det(np.eye(self.k)[list(q)])
                t = s
                for m in range(self.k):
                    t = t * g[m, ..., p[m], q[m]]
                psi = psi + t
        return jnp.log(jnp.maximum(jnp.abs(psi), 1e-300)) + 1j * jnp.pi * (psi < 0)


def build(inst):
    import json, os
    return Geminals(n=int(os.environ.get("APSG_N", 181)), k=int(inst["params"]["N_up"]))
