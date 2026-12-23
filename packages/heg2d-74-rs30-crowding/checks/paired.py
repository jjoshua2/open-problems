"""Paired energy of the PR #95 state on samples of the packaged state: python paired.py RUN.npy STRIDE OUT.npz

With u = log|psi_95| - log|psi_new| and shared nodes, E_95 = <e^(2u) (E_L + K |grad u|^2)> / <e^(2u)> over psi_new^2.
"""
import sys
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from native import *
import pinned

y = np.load(sys.argv[1], mmap_mode="r")[:, :: int(sys.argv[2])]
new, old = pinned.crowding().make_crowd(74, xp=jnp), pinned.pr95().make_extended(74, xp=jnp)

def one(v):
    (l0, s0), g0 = jax.value_and_grad(lambda q: new(q)[::-1], has_aux=True)(v)
    (l1, s1), g1 = jax.value_and_grad(lambda q: old(q)[::-1], has_aux=True)(v)
    return jnp.array([l1 - l0, s0 * s1, 5e5 / N * ((g1 - g0) ** 2).sum()])

f = jax.jit(lambda b: jax.lax.map(one, b, batch_size=8))
m, k = y.shape[:2]
x = np.array(y[:, :, 7:]).reshape(m * k, -1) * RS
size = 1024
pad = np.concatenate([x, np.repeat(x[-1:], -len(x) % size, 0)])
out = np.concatenate([np.array(f(jnp.asarray(pad[i:i + size]))) for i in range(0, len(pad), size)])[: len(x)]
np.savez(sys.argv[3], u=out[:, 0].reshape(m, k), sign=out[:, 1].reshape(m, k), kin=out[:, 2].reshape(m, k),
         local=y[:, :, 2], grad=y[:, :, 3], E=y[:, :, 5])
