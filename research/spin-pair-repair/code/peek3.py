import numpy as np, jax.numpy as jnp, core
from s2eval import make_s2
for s, fn in [(5, '../out/rw_square_58_P_29_29_5_snap.npz'), (50, '../out/rw_square_58_P_29_29_50.npz')]:
    name = f'square_58_P_29_29_{s}'
    inst, f, par = core.load(name)
    z = np.load(fn); d = int(z['done'])
    g = make_s2(f, par, 58, float(s))
    V = []; R = []
    for c in range(min(d, 64)):
        v, rat = g(jnp.asarray(z['x'][c] / s)); V.append(float(v)); R.append(np.asarray(rat))
    rat0 = z['ssw'][:len(V)] * z['s0'][:len(V), None] * np.exp(z['lsw'][:len(V)] - z['l0'][:len(V), None])
    R = np.array(R)
    print(s, 'n', len(V), 's2eval mean', np.mean(V), 'rw mean', (29 - rat0.sum(1)).mean(), 'max|rat diff|', np.abs(R - rat0).max())
