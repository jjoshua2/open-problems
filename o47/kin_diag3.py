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
import adjust_state as AS
import score_arms as SA
from cell_eval import ewald
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
KEYS = SA.KEYS
models = {k: AS.model(False, 50, k) for k in KEYS}
G = {}; LAP = {}
for k in KEYS:
    f = lambda zz, k=k: models[k](zz[None])[1][0]
    G[k] = jax.jit(jax.grad(f))
    def mk(k=k, f=f):
        g1 = jax.grad(f)
        def lap(zz):
            def body(i, acc):
                e = jnp.zeros(52).at[i].set(1.)
                _, hv = jax.jvp(g1, (zz,), (e,))
                return acc + hv[i]
            return jax.lax.fori_loop(0, 52, body, 0.)
        return jax.jit(lap)
    LAP[k] = mk()
def fd_lap(k, x, h):
    acc = 0.
    for i in range(52):
        e = np.zeros(52); e[i] = h
        acc += (G[k](jnp.asarray(x + e))[i] - G[k](jnp.asarray(x - e))[i]) / (2 * h)
    return float(acc)
cfgs = [(60, 0, 0), (60, 2, 3), (60, 4, 5), (60, 6, 2), (60, 8, 7)]
for (bi, ri, ci) in cfgs:
    x = z['x'][ri, ci] % L
    row = bi * 5 + ri // 2
    V = ewald((x / L).reshape(1, 26, 2), False)[0]
    for k in KEYS:
        g = np.asarray(G[k](jnp.asarray(x)))
        lj = float(LAP[k](jnp.asarray(x)))
        Ej = 1e6 * (-.5 * (lj + g @ g) + V / L) / 26
        Es = sc[k][row, ci, 1]
        line = f'cfg {ri},{ci} {k:11s} scored {Es:.3f} jvp {Ej:.3f} diff {Ej-Es:+.3f}'
        if k in ('shape', 'base') and ri in (0, 2):
            for h in (2e-3, 5e-4):
                lf = fd_lap(k, x, h)
                Ef = 1e6 * (-.5 * (lf + g @ g) + V / L) / 26
                line += f' | fd(h={h}) {Ef:.3f} diff {Ef-Es:+.3f}'
        print(line, flush=True)
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
