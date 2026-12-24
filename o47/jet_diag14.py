#!/usr/bin/env python3
"""O-47: identify the jet 'div' term: compare with the directional derivative of log|det J| along the transported gradient."""
import os, sys, resource
try: open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception: pass
HERE = '/workspace/o47_marginal_start'
sys.path.insert(0, os.path.join(HERE, 'o47'))
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[1:1] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import cell_bank as cb
import score_arms as SA
from cell_eval import ewald
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
from cell_bank import geometry
from common import par
A = geometry(False)[0]
ii, jj = np.triu_indices(26, 1)
shifts = np.array([(a, b) for a in range(-2, 3) for b in range(-2, 3)]) @ A
alpha = 4 * np.pi ** 2 * np.array([.65, 1., 1.6, 2.5, 4., 6.5])
def field(x):
    z = x.reshape(26, 2)
    d = z[ii] - z[jj]
    d = d - jnp.round(d @ jnp.linalg.inv(A).T) @ A
    v = d[:, None, :] + shifts
    t = jnp.sum(v * v, axis=-1)
    w = -jnp.pi / 156 * (jnp.exp(-alpha * t[:, :, None]) @ par)
    u = jnp.sum(w[:, :, None] * v, axis=1)
    return jnp.zeros((26, 2)).at[ii].add(u).at[jj].add(-u).ravel()
def flown(x, n): return jax.lax.fori_loop(0, n, lambda i, z: z + field(z) / 8, x)
logdet = {n: jax.jit(lambda x, n=n: jnp.linalg.slogdet(jax.jacfwd(lambda q: flown(q, n))(x))[1]) for n in range(1, 17)}
glogdet = {n: jax.jit(jax.grad(logdet[n])) for n in range(1, 17)}
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
for (bi, ri, ci) in [(60, 0, 0)]:
    p = (z['x'][ri, ci] % L) / L
    xu = p[None]
    sN, lgN, EN, GN = S.native(xu)
    rows = np.column_stack([EN, [ewald(xu.reshape(1, 26, 2), False)[0]], xu, GN])
    x, u = cb.positions(rows, 26)
    y = x.copy(); v = u.copy(); div = 0.
    for i in range(1, 17):
        d, H, T = cb.tensor(False)(y, v)
        Jm = np.eye(52) + H / 8
        inv = np.linalg.inv(Jm)
        dd = -np.einsum('nij,nij->n', inv, T)[0] / 8
        div += dd
        # directional derivative of log det of step Jacobian along v: trace(Jm^{-1} dH[v]/8)
        # gradient of total logdet at input x dotted with u
        v = cb.mul(Jm, v)
        y = y + d.reshape(y.shape) / 8
        gl = np.asarray(glogdet[i](jnp.asarray(x.reshape(52))))
        print(f'n={i:2d} div_acc {div:.5f}  -u.grad_x logdet_n(x) {-float(gl @ u.reshape(52)):.5f}   step term {dd:.5f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
