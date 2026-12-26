import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, itertools, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import jax, jax.numpy as jnp
import tj_common as T
import ghfds as G
import tj_energy as E

name = sys.argv[1]
inst = T.load_instance(name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = inst["n_sites"], pp["n_up"], pp["n_dn"]
hi, H, cl2, p2 = E.verifier_system(inst)
states = []
for holes in itertools.combinations(range(n), n - nu - nd):
    rest = [i for i in range(n) if i not in holes]
    for ups in itertools.combinations(rest, nu):
        s = np.zeros(2 * n, dtype=np.int8)
        for i in rest:
            s[n + i if i in ups else i] = 1
        states.append(s)
states = np.array(states)
index = {tuple(s.tolist()): k for k, s in enumerate(states)}
D = len(states)
rows, cols, vals = [], [], []
for a in range(0, D, 4096):
    xp, mels = E.connected(H, states[a:a + 4096])
    for k in range(xp.shape[0]):
        for m in range(xp.shape[1]):
            if mels[k, m] != 0.0:
                rows.append(index[tuple(xp[k, m].tolist())]); cols.append(a + k); vals.append(mels[k, m])
Hm = sp.csr_matrix((vals, (rows, cols)), shape=(D, D))
print(name, "dim", D, "asym", abs(Hm - Hm.T).max())
t0 = time.time()
ev, evec = spla.eigsh(Hm, k=1, which="SA", tol=1e-10)
print("ED ground energy", ev[0], "per site", ev[0] / n, "time", round(time.time() - t0, 1))
np.save(f"states_{n}.npy", states)
np.save(f"gs_{n}.npy", evec[:, 0])
sp.save_npz(f"H_{n}.npz", Hm)

w, v, h = T.free_orbitals(inst, cl)
for nh in [1, 4]:
    p = G.init_params(jax.random.PRNGKey(1), n, nu, nd, nh, 16, v[:, :nu], v[:, :nd], scale=0.0)
    f, fb = G.make_logpsi(n, nu, nd, nh)
    lps = []
    for a in range(0, D, 8192):
        lps.append(np.asarray(fb(p, states[a:a + 8192])))
    lp = np.concatenate(lps)
    psi = np.exp(lp.real - lp.real.max()) * np.real(np.exp(1j * lp.imag))
    print(" nh", nh, "zero-amplitude configs", int(np.sum(np.abs(psi) < 1e-12 * np.abs(psi).max())),
          "Gutz. Fermi sea energy", float(psi @ (Hm @ psi) / (psi @ psi)),
          "overlap^2 with GS", float((psi @ evec[:, 0]) ** 2 / (psi @ psi)))
