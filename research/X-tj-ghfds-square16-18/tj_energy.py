"""Local energy in the verifier's convention, and comparison against the verifier's t-J operator."""
import sys
import numpy as np
import jax
import jax.numpy as jnp

VERIFIER = "/workspace/x_dense_3d_14_38/verifier1143"


def verifier_system(inst):
    sys.path.insert(0, VERIFIER)
    from qrec_verify import tj
    hi, H, g, cl, p = tj.build(inst)
    return hi, H, cl, p


def connected(H, X):
    xp, mels = H.get_conn_padded(jnp.asarray(X))
    return np.asarray(xp), np.asarray(mels)


def local_energy(logpsi_b, p, H, X):
    xp, mels = H.get_conn_padded(jnp.asarray(X))
    B, M, D = xp.shape
    lp0 = logpsi_b(p, xp[:, 0])
    lpk = logpsi_b(p, xp.reshape(B * M, D)).reshape(B, M)
    ratio = jnp.exp(lpk - lp0[:, None])
    eloc = jnp.sum(mels * ratio, axis=1)
    return eloc


def random_configs(rng, n, n_up, n_dn, k):
    out = []
    base = np.array([1] * n_up + [2] * n_dn + [0] * (n - n_up - n_dn))
    for _ in range(k):
        perm = rng.permutation(base)
        out.append(np.concatenate([(perm == 2), (perm == 1)]).astype(np.int8))
    return np.array(out)
