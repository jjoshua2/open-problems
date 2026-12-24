import numpy as np, jax, jax.numpy as jnp, itertools, sys
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import continuum as cn
import bcc27 as b
s = np.load('diag/it14_samples.npz'); X = s['X']; E = s['E']
z = np.load('packaged/bcc27_rs30_it14.npz'); C = b.Cell(30.); P = {k: jnp.asarray(z[k], float) for k in z.files if k != 'rs'}
L = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(27, 3) / 30.)))
cell = cn.make_cell(3, 'bcc', 27, 0, 30.); h = cn.fd_step(cell)
def fd_T(Xb, h):
    Xb = np.asarray(Xb); l0 = np.asarray(L(jnp.asarray(Xb))); lap = np.zeros(len(Xb), complex); per = []
    for j in range(Xb.shape[1]):
        Xp = Xb.copy(); Xp[:, j] += h; Xm = Xb.copy(); Xm[:, j] -= h
        c = np.exp(np.asarray(L(jnp.asarray(Xp))) - l0) + np.exp(np.asarray(L(jnp.asarray(Xm))) - l0) - 2
        lap += c; per.append(c)
    return -0.5 * lap / h ** 2 * 1e6 / 27, np.array(per)
loc = jax.jit(b.make_local(C))
for idx in [485, 180, 84]:
    x = X[idx:idx+1]
    Eo = float(loc(P, jnp.asarray(X[idx] / 30.))[0].real)
    for hh in [h, h/3, h/10, h/30]:
        T, per = fd_T(x, hh)
        k = np.argsort(-np.abs(per[:, 0]))[:2]
        print('idx', idx, 'Eours %.1f' % Eo, 'h %.5f' % hh, 'Tfd %.1f' % T[0].real, 'worst coords', [(int(kk), '%.3g' % per[kk, 0].real) for kk in k])
    # scan log|psi| along the worst coordinate
    T, per = fd_T(x, h); kk = int(np.argmax(np.abs(per[:, 0])))
    ts = np.linspace(-3*h, 3*h, 25); pts = []
    for t in ts:
        y = x.copy(); y[0, kk] += t; pts.append(y[0])
    v = np.asarray(L(jnp.asarray(pts)))
    print('   coord', kk, 'scan t/h, log|psi|, phase:')
    print('   ', ' '.join('%.2f' % (t/h) for t in ts[::3]))
    print('   ', ' '.join('%.4f' % q for q in v.real[::3]))
    print('   ', ' '.join('%.3f' % q for q in v.imag[::3]))
