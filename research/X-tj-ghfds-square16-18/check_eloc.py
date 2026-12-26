import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys
import numpy as np
import jax
import jax.numpy as jnp
import tj_common as T
import ghfds as G
import tj_energy as E

name = sys.argv[1]
nh = int(sys.argv[2]) if len(sys.argv) > 2 else 4
inst = T.load_instance(name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = inst["n_sites"], pp["n_up"], pp["n_dn"]
w, v, h = T.free_orbitals(inst, cl)
rng = np.random.default_rng(0)
# random orbitals so the hidden block matters and signs are exercised
ou = v[:, :nu] + 0.3 * rng.standard_normal((n, nu))
od = v[:, :nd] + 0.3 * rng.standard_normal((n, nd))
p = G.init_params(jax.random.PRNGKey(1), n, nu, nd, nh, 16, ou, od, scale=0.5)
p["C_up"] = jnp.asarray(0.3 * rng.standard_normal((n, nh)))
p["C_dn"] = jnp.asarray(0.3 * rng.standard_normal((n, nh)))
f, fb = G.make_logpsi(n, nu, nd, nh)
hi, H, cl2, p2 = E.verifier_system(inst)
X = E.random_configs(rng, n, nu, nd, 64)
el = np.asarray(E.local_energy(fb, p, H, X))
# independent brute-force reference: dense Hamiltonian from verifier connections on the full space
print(name, "nh", nh, "samples", len(X))
print("eloc[:6]", np.round(el[:6], 8))
print("max |Im|", np.max(np.abs(el.imag)))

# Reference: build the Hamiltonian densely on the constrained space by enumerating configurations
import itertools
states = []
for holes in itertools.combinations(range(n), n - nu - nd):
    rest = [i for i in range(n) if i not in holes]
    for ups in itertools.combinations(rest, nu):
        s = np.zeros(2 * n, dtype=np.int8)
        for i in rest:
            if i in ups:
                s[n + i] = 1
            else:
                s[i] = 1
        states.append(s)
states = np.array(states)
print("hilbert dim", len(states))
index = {tuple(s.tolist()): k for k, s in enumerate(states)}
lp_all = np.asarray(fb(p, states))
psi = np.exp(lp_all.real) * np.where(np.exp(1j * lp_all.imag).real < 0, -1.0, 1.0)
xp, mels = E.connected(H, states)
D = len(states)
Hpsi = np.zeros(D)
for k in range(D):
    for m in range(xp.shape[1]):
        if mels[k, m] != 0:
            Hpsi[k] += mels[k, m] * psi[index[tuple(xp[k, m].tolist())]]
el_ref = Hpsi / psi
sub = [index[tuple(s.tolist())] for s in X]
diff = np.max(np.abs(el.real[np.argsort(sub)] * 0 + 0))  # placeholder
d = np.max(np.abs(el.real - el_ref[sub]))
print("max |E_loc - E_loc_dense| on 64 configs:", d)
print("variational energy over full space:", float(np.sum(psi**2 * el_ref) / np.sum(psi**2)))
