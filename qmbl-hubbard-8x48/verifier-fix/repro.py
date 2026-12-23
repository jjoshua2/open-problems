"""Burn-in of the scorer on a state whose energy is known exactly: a Slater determinant (Wick's theorem), 6x6 periodic
Hubbard model, U = 8, 18 + 18 electrons in the orbitals of a staggered mean field. usage: repro.py <verifier> [seeds]"""
import sys
sys.path.insert(0, sys.argv[1])
import jax
jax.config.update("jax_enable_x64", True)
import flax.linen as nn, jax.numpy as jnp, netket as nk, numpy as np
from qrec_verify import hamiltonians as Hm, score as SC
import os
L, NF, U, M = 6, 18, 8.0, float(os.environ.get("M", 12))
hi, H, g = Hm.hubbard(L, L, NF, NF, U)
nb, _ = Hm.square_bonds(L, L)
T = np.zeros((L * L, L * L))
for i, j, s in nb: T[i, j] -= s; T[j, i] -= s
stag = np.array([(-1) ** (x + y) for x in range(L) for y in range(L)])
rng = np.random.default_rng(0); eps = 1e-3 * np.diag(rng.normal(size=L * L))        # lifts the open shell's degeneracy
orb = [np.linalg.eigh(T + eps + s * M * np.diag(stag))[1][:, :NF] for s in (1, -1)]       # down, up
rho = [o @ o.T for o in orb]
exact = sum((T * r).sum() for r in rho) + U * (np.diag(rho[0]) * np.diag(rho[1])).sum()
O = jnp.asarray(np.stack(orb))
class Det(nn.Module):
    @nn.compact
    def __call__(self, x):
        c = self.param("c", nn.initializers.zeros, (), jnp.float64)
        def one(y):
            out = c + 0j
            for s in range(2):
                k = jnp.nonzero(y[s * L * L:(s + 1) * L * L] > 0.5, size=NF)[0]
                sg, la = jnp.linalg.slogdet(O[s][k]); out = out + la + jnp.log(sg + 0j)
            return out
        return jax.vmap(one)(x.reshape(-1, x.shape[-1])).reshape(x.shape[:-1])
if __name__ == "__main__":
    system = Hm.System("test/6x6", hi, H, g, L * L, L, L, {"axes": ("P", "P")})
    inst = {"instance_id": "test/6x6", "model": "Hubbard", "lattice": "square", "n_sites": L * L, "boundary": "P",
            "params": {"Nf": NF, "U": U}, "rows": []}
    m = Det(); v = m.init(jax.random.key(0), jnp.zeros((1, 2 * L * L)))
    print(f"NetKet {nk.__version__}, exact energy per site {exact / L**2:.6f}")
    for ms in map(int, os.environ.get('MS', '8192,131072').split(',')):
        for seed in map(int, sys.argv[2:] or ["1", "2", "3"]):
            c = SC.evaluate(inst, m, v, seed=seed, system=system, min_samples=ms, log=lambda *a: None)
            e, s = c["energy_per_site"], c["sigma_per_site"]; th = next(x for x in c["gates"] if x["name"] == "thermalisation")
            print(f"budget {ms:6d} seed {seed}: {e:.6f} +- {s:.6f}, off by {(e - exact / L**2) / s:+6.1f} sigma, status {c['status']}, {th['detail']}, {c['wall_s']:.0f} s", flush=True)
