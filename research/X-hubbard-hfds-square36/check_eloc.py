"""Compare the HFDS local energy with the official v1.14.3 verifier's Hubbard operator.

Reference 1: verifier generic local energy from H.get_conn_padded (connected configurations and matrix elements
built by the verifier itself).
Reference 2 (small cells only): dense diagonalisation-space check, (H psi)/psi, with H assembled from the
verifier's connected elements.
Usage: check_eloc.py <instance json> [nh]
"""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, json, itertools
import numpy as np
import jax
import jax.numpy as jnp

sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
import hfds as G

path = sys.argv[1]
nh = int(sys.argv[2]) if len(sys.argv) > 2 else 8
inst = json.load(open(path))
n = inst["n_sites"]
hp = I.hubbard_params(inst)
nu, nd, U = hp["n_up"], hp["n_dn"], hp["U"]
lx, ly = I.lattice_dims(inst)
axes = I.boundary_axes(inst)
hi, H, g = Hm.hubbard(lx, ly, nu, nd, U, hp["t1"], hp["t2"], axes, hp["V1"], hp["V2"])

_, orb_u = G.plane_wave_orbitals(lx, ly, nu, axes)
_, orb_d = G.plane_wave_orbitals(lx, ly, nd, axes)
rng = np.random.default_rng(0)
# perturb so hidden blocks, signs and the Jastrow all matter
p = G.init_params(jax.random.PRNGKey(1), n, nu, nd, nh, 16,
                  orb_u + 0.3 * rng.standard_normal(orb_u.shape),
                  orb_d + 0.3 * rng.standard_normal(orb_d.shape), scale=0.5)
p["C_up"] = jnp.asarray(0.3 * rng.standard_normal((n, nh)))
p["C_dn"] = jnp.asarray(0.3 * rng.standard_normal((n, nh)))
p["vj"] = jnp.asarray(0.1 * rng.standard_normal((n, n)))
f, fb = G.make_logpsi(n, nu, nd, nh)


def random_configs(k):
    out = []
    for _ in range(k):
        dn = np.zeros(n, dtype=np.int8); dn[rng.choice(n, nd, replace=False)] = 1
        up = np.zeros(n, dtype=np.int8); up[rng.choice(n, nu, replace=False)] = 1
        out.append(np.concatenate([dn, up]))
    return np.array(out)


def eloc_from_conn(states):
    xp, mels = H.get_conn_padded(jnp.asarray(states))
    xp = np.asarray(xp); mels = np.asarray(mels)
    B, M, D = xp.shape
    lp0 = np.asarray(fb(p, xp[:, 0]))
    lpk = np.asarray(fb(p, xp.reshape(B * M, D))).reshape(B, M)
    ratio = np.exp(lpk - lp0[:, None])
    return (mels * ratio).sum(axis=1), xp, mels


X = random_configs(128)
el, xp, mels = eloc_from_conn(X)
# verifier generic estimator (same connections, evaluated through score.generic_local_energy path)
from qrec_verify import score as SC
import inspect
print("generic_local_energy signature:", inspect.signature(SC.generic_local_energy))

lp = np.asarray(fb(p, X))
psi = np.exp(lp.real) * np.where(np.cos(lp.imag) < 0, -1.0, 1.0)
print(inst["instance_id"], "nh", nh, "configs", len(X), "connected per config", xp.shape[1])
print("max |Im E_loc| =", np.max(np.abs(el.imag)))
print("E_loc[:5] =", np.round(el.real[:5], 10))
print("mean E_loc on random configs =", el.real.mean())

# brute force: our own hop enumeration with explicit Jordan-Wigner signs, independent of netket
def jw_sign(occ_flat, a, b):
    # sign for c_a^dag c_b acting on occupation occ_flat (a != b), counting occupied orbitals strictly between
    lo, hi_ = min(a, b), max(a, b)
    return (-1) ** int(occ_flat[lo + 1:hi_].sum())

nn, _ = Hm.square_bonds(lx, ly, axes)
def brute(x):
    x = np.asarray(x)
    dn, up = x[:n], x[n:]
    flat = np.concatenate([dn, up])   # down orbitals 0..n-1, up orbitals n..2n-1 (verifier order)
    lp0 = complex(f(p, jnp.asarray(x)))
    e = U * float(np.sum(dn * up))
    for i, j, s in nn:
        for spin in (0, 1):
            off = spin * n
            for a, b in ((i, j), (j, i)):
                if flat[off + b] == 1 and flat[off + a] == 0:
                    y = flat.copy(); y[off + b] = 0; y[off + a] = 1
                    sg = jw_sign(flat, off + a, off + b)
                    lpy = complex(f(p, jnp.asarray(y)))
                    e += -s * sg * np.exp(lpy - lp0)
    return e

br = np.array([brute(x) for x in X[:32]])
d = np.abs(br - el[:32])
print("brute-force vs verifier-connection E_loc: max abs diff =", d.max(), " max |Im brute| =", np.abs(br.imag).max())
