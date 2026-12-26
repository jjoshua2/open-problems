import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys
import numpy as np
import scipy.sparse as sp
import jax, jax.numpy as jnp
import tj_common as T
import ghfds as G

name, ckpt, nh = sys.argv[1], sys.argv[2], int(sys.argv[3])
inst = T.load_instance(name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = inst["n_sites"], pp["n_up"], pp["n_dn"]
states = np.load(f"states_{n}.npy")
Hm = sp.load_npz(f"H_{n}.npz")
gs = np.load(f"gs_{n}.npy")
d = np.load(ckpt, allow_pickle=True)
w, v, h = T.free_orbitals(inst, cl)
p = G.init_params(jax.random.PRNGKey(0), n, nu, nd, nh, 32, v[:, :nu], v[:, :nd])
leaves, treedef = jax.tree.flatten(p)
p = jax.tree.unflatten(treedef, [jnp.asarray(d[f"p{i}"]) for i in range(len(leaves))])
f1, fb = G.make_logpsi(n, nu, nd, nh)
zs = []
for s0 in range(0, len(states), 16384):
    zs.append(np.asarray(fb(p, states[s0:s0 + 16384])))
z = np.concatenate(zs)
psi = np.exp(z.real - z.real.max()) * np.real(np.exp(1j * z.imag))
Hpsi = Hm @ psi
nrm = psi @ psi
E = psi @ Hpsi / nrm
var = (Hpsi @ Hpsi) / nrm - E ** 2
print(f"{ckpt} step {d['step'] if 'step' in d.files else '-'} E {E:.8f} variance {var:.6e} overlap2 {(psi@gs)**2/nrm:.6f}")
# energy distribution: weight by |psi|^2 of local energy
loc = Hpsi / np.where(np.abs(psi) > 1e-300, psi, 1e-300)
wt = psi ** 2 / nrm
order = np.argsort(loc)
cw = np.cumsum(wt[order])
for q in [0.001, 0.01, 0.5, 0.99, 0.999]:
    print("  local-energy quantile", q, loc[order][np.searchsorted(cw, q)])
print("  weight where |psi| < 1e-6 max:", wt[np.abs(psi) < 1e-6 * np.abs(psi).max()].sum())
