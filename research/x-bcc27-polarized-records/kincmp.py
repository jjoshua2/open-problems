import sys, numpy as np, jax, jax.numpy as jnp
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import continuum as cn
import bcc27 as b
s = np.load(sys.argv[1]); X = s['X']; E = s['E']; rs = float(s['rs'])
z = np.load(sys.argv[2]); 
C = b.Cell(rs); P0 = b.init(C); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
cell = cn.make_cell(3, 'bcc', 27, 0, rs); h = cn.fd_step(cell); print('fd step bohr', h, 'rs units', h/rs)
lpb = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3) / rs)))
def fd_T(Xb):
    Xb = np.asarray(Xb); l0 = np.asarray(lpb(jnp.asarray(Xb)))
    lap = np.zeros(len(Xb), complex)
    for j in range(Xb.shape[1]):
        Xp = Xb.copy(); Xp[:, j] += h; Xm = Xb.copy(); Xm[:, j] -= h
        lap += np.exp(np.asarray(lpb(jnp.asarray(Xp))) - l0) + np.exp(np.asarray(lpb(jnp.asarray(Xm))) - l0) - 2
    return -0.5 * lap / h ** 2 * 1e6 / b.N
loc = jax.jit(b.make_local(C))
Trr = []; 
for i in range(0, len(X), 64):
    pass
Tf = fd_T(X)
# our kinetic = E - V
Vb = np.array([1e6 / b.N * float(C.vfun(jnp.asarray(x))) for x in X])
T_ours = E - Vb
d = T_ours - Tf.real
print('n', len(X), 'mean E ours %.1f' % E.mean(), 'mean E with fd kinetic %.1f' % (Tf.real + Vb).mean())
print('T ours mean %.1f  T fd mean %.1f' % (T_ours.mean(), Tf.real.mean()))
print('diff quantiles', np.round(np.quantile(d, [0, .01, .05, .5, .95, .99, 1]), 1))
big = np.argsort(-np.abs(d))[:8]
for i in big: print('  idx', i, 'Tours %.1f Tfd %.1f E %.1f logpsi %.3f' % (T_ours[i], Tf.real[i], E[i], float(np.asarray(lpb(jnp.asarray(X[i:i+1])))[0].real)))
