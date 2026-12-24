#!/usr/bin/env python3
"""O-47: compare stored jet arm energies with direct Laplacian-form and gradient-form local energies."""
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
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
KEYS = SA.KEYS
S = SA.Scorer()
M = {k: AS.model(False, 50, k) for k in KEYS}
st = state(False, 50, False)
def parts(logf):
    g1 = jax.grad(logf)
    def obs(z):
        g = g1(z)
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        lap = jax.lax.fori_loop(0, 52, body, 0.)
        return logf(z), g, lap
    return jax.jit(obs)
P = {k: parts(lambda z, k=k: M[k](z[None])[1][0]) for k in KEYS}
PN = parts(lambda z: st(z)[1])
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
print('scores keys', list(sc.keys()))
for (bi, ri, ci) in [(60, 0, 0), (60, 2, 3), (60, 4, 5)]:
    x = z['x'][ri, ci] % L
    row = bi * 5 + ri // 2
    V = ewald((x / L).reshape(1, 26, 2), False)[0]
    out, nat = S.arms((x / L)[None])
    lg, g, lap = (np.asarray(v) for v in PN(jnp.asarray(x)))
    TL = -.5 * (lap + g @ g); TG = .5 * (g @ g)
    print(f'cfg {ri} {ci}: V {V:.6f}  native E stored {float(nat["E_native"][0]):.6f}  direct lap-form {1e6*(TL+V/L)/26:.6f}  direct grad-form {1e6*(TG+V/L)/26:.6f}')
    for k in KEYS:
        lg, g, lap = (np.asarray(v) for v in P[k](jnp.asarray(x)))
        TL = -.5 * (lap + g @ g); TG = .5 * (g @ g)
        EL = 1e6 * (TL + V / L) / 26; EG = 1e6 * (TG + V / L) / 26
        Es = sc[k][row, ci, 1]
        print(f'  {k:11s} stored {Es:.6f} arms {out[k][0,1]:.6f} | lap-form {EL:.6f} (d {EL-Es:+.4f}) | grad-form {EG:.6f} (d {EG-Es:+.4f}) | lap {lap:.6e} |g|^2 {g@g:.6e} log {lg:.6f} lw_stored {sc[k][row,ci,0]:.6f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
