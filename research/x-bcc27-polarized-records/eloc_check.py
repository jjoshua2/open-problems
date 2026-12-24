"""Compare our make_local energy with the verifier's revrev local energy (stored in diag/vloc_it14.npz, old ansatz) on the same configs.
For the new ansatz, also compare with the verifier's fdpsi kinetic energy computed directly."""
import os, sys, json, numpy as np
sys.path.insert(0, '.'); sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import bcc27 as b, jax, jax.numpy as jnp
s = np.load('diag/it14_fixed.npz'); X = s['X'][:int(sys.argv[1]) if len(sys.argv) > 1 else 64]
z = np.load('packaged/bcc27_rs30_it14.npz'); C = b.Cell(30.); P = {k: jnp.asarray(z[k], float) for k in z.files if k != 'rs'}
loc = jax.jit(jax.vmap(lambda x: b.make_local(C)(P, x)[0].real))
Eo = np.concatenate([np.asarray(loc(jnp.asarray(X[i:i+8] / 30.))) for i in range(0, len(X), 8)])
class M:
    def apply(self, v, x):
        xs = jnp.asarray(x, jnp.float64).reshape(-1, b.N, 3) / 30.
        return jax.vmap(lambda q: b.logpsi(C, P, q))(xs)
from qrec_verify import continuum as cn
cell = cn.make_cell(3, 'bcc', 27, 0, 30.); ew = cn.Ewald.build(cell.A)
for m in ['revrev', 'fdpsi']:
    f = jax.jit(cn.local_energy_parts_fn(M(), {}, cell, ew, m))
    Ev = np.concatenate([np.asarray(f(jnp.asarray(X[i:i+8]))[0]) for i in range(0, len(X), 8)]).real * 1e6 / 27
    d = Ev - Eo
    print(m, 'n %d verifier mean %.2f our mean %.2f diff mean %.3g max|diff| %.3g' % (len(X), Ev.mean(), Eo.mean(), d.mean(), np.abs(d).max()))
