"""Marshall-signed, translation-symmetric RBM for the J1-J2 model on an L x L torus (QMBL convention:
sites i = x * L + y, configurations +-1). log psi(s) = i*pi*(number of up spins on sublattice A) + RBMSymm(s).
Apache-2.0."""
import jax, jax.numpy as jnp
import flax.linen as nn
import netket as nk
import numpy as np

L = 6
ALPHA = 8


class MarshallRBM(nn.Module):
    L: int = L
    alpha: int = ALPHA

    def setup(self):
        g = nk.graph.Square(self.L, pbc=True)   # NetKet's Square/Grid uses i = x * L + y
        self.rbm = nk.models.RBMSymm(symmetries=g.translation_group(), alpha=self.alpha,
                                     param_dtype=complex)
        sub = np.array([(i // self.L + i % self.L) % 2 for i in range(self.L * self.L)])
        self.subA = jnp.asarray(sub == 0)

    def __call__(self, x):
        x = jnp.asarray(x)
        nup_A = jnp.sum(jnp.where(self.subA, (x > 0), False), axis=-1)
        return self.rbm(x) + 1j * jnp.pi * nup_A


def build_model():
    return MarshallRBM()
