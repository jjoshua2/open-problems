#!/usr/bin/env python3
"""O-47: per-flow-step anatomy. Compare the jet kinetic energy after n flow steps with the direct autodiff
Laplacian-form kinetic energy of the n-step transported base state (cell_state.build m=n, key='old'),
and with the gradient-form kinetic energy. Coordinates: input x (unit), physical y_n = flow_n(x)."""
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
import cell_state, cell_bank as cb
import score_arms as SA
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
st = state(False, 50, False)
def parts_unit(logf_unit):
    g1 = jax.grad(logf_unit)
    def obs(z):
        g = g1(z)
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        return logf_unit(z), g, jax.lax.fori_loop(0, 52, body, 0.)
    return jax.jit(obs)
PN = parts_unit(lambda z: st(z)[1])
steps = [0, 16]
models = {}
for n in steps:
    if n == 0:
        models[n] = parts_unit(lambda z: st(z)[1])
    elif n == 16:
        m = cell_state.build(False, 50, m=16, key='old')
        models[n] = parts_unit(lambda z, m=m: m((z * L)[None])[1][0])
c = 1e6 / (26 * L * L)
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 4, 5)]:
    p = (z['x'][ri, ci] % L) / L
    xu = p[None]
    sN, lgN, EN, GN = S.native(xu)
    rows = np.column_stack([EN, [ewald(xu.reshape(1, 26, 2), False)[0]], xu, GN])
    x, u = cb.positions(rows, 26)
    _, outs = cb.group(x, u, rows[:, 0], np.zeros(1), False, 50, [1, 2, 4, 8, 16])
    v_old = cb.vector(50, 16, 'old')
    print(f'cfg {ri} {ci}: native E {EN[0]:.4f}')
    # step 0
    lg, g, lap = (np.asarray(q) for q in PN(jnp.asarray(p)))
    print(f'  n= 0 direct lap-form {1e6*(-.5*(lap+g@g)/L**2 + ewald(p.reshape(1,26,2),False)[0]/L)/26:.4f}')
    # positions after n steps
    for n, (zz, l, h) in zip([1, 2, 4, 8, 16], outs):
        if n != 16: continue
        y = x.copy()
        for i in range(n):
            d, H, T = cb.tensor(False)(y, np.zeros((1, 52)))
            y = y + d.reshape(y.shape) / 8
        base16 = cb.cost(zz, cb.features(x, False, 50)[0], l, h, cb.vector(50, n, 'old'))  # old amplitude included
        Vn = ewald(y, False)[0]
        lg, g, lap = (np.asarray(q) for q in models[n](jnp.asarray(y.reshape(52))))
        g2 = float(g @ g); lapu = float(lap)
        Edir = c * (-.5 * (lapu + g2)) + 1e6 * Vn / L / 26
        Egrad = c * (.5 * g2) + 1e6 * Vn / L / 26
        # transported native with the old amplitude (the 'old' key includes amplitude), separate
        print(f'  n={n:2d} old-16 jet E {base16[0,1]:.4f} | direct lap-form of n-step transported native {Edir:.4f} (gap {Edir-base16[0,1]:+.4f}) | grad-form {Egrad:.4f} | lap_unit {lapu:.3f} g2 {g2:.3f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
