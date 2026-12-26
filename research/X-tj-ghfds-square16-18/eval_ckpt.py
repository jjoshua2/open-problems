"""Exact full-enumeration energy of saved G-HFDS checkpoints on square_16 (width inferred from W1)."""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys
import numpy as np
import scipy.sparse as sp
import jax, jax.numpy as jnp
import tj_common as T
import ghfds as G

name = "square_16_O_h2_J0.4"
inst = T.load_instance(name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = 16, 7, 7
states = np.load("states_16.npy")
Hm = sp.load_npz("H_16.npz")
gs = np.load("gs_16.npy")
w, v, h = T.free_orbitals(inst, cl)
for ck in sys.argv[1:]:
    d = np.load(ck, allow_pickle=True)
    nh = d["p0"].shape[1]
    width = d["p2"].shape[1]
    p = G.init_params(jax.random.PRNGKey(0), n, nu, nd, nh, width, v[:, :nu], v[:, :nd])
    leaves, td = jax.tree.flatten(p)
    p = jax.tree.unflatten(td, [jnp.asarray(d[f"p{i}"]) for i in range(len(leaves))])
    f1, fb = G.make_logpsi(n, nu, nd, nh)
    z = np.concatenate([np.asarray(fb(p, states[s:s + 16384])) for s in range(0, len(states), 16384)])
    psi = np.exp(z.real - z.real.max()) * np.real(np.exp(1j * z.imag))
    nrm = psi @ psi
    E = psi @ (Hm @ psi) / nrm
    Hp = Hm @ psi
    var = Hp @ Hp / nrm - E ** 2
    print(f"{ck} nh {nh} width {width} step {int(d['step']) if 'step' in d.files else '-'} E {E:.8f} var {var:.5e} overlap2 {(psi@gs)**2/nrm:.6f}", flush=True)
