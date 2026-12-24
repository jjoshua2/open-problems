#!/usr/bin/env python3
"""Diagnose o47_kinetic.py vs stored scored arm energies on a few recorded configs."""
import os, sys, time, resource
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
KEYS = SA.KEYS
S = SA.Scorer()
models = {k: AS.model(False, 50, k) for k in KEYS}
def parts(m):
    def logf(z): return m(z[None])[1][0]
    g1 = jax.grad(logf)
    def obs(z):
        lg = logf(z); g = g1(z)
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        lap = jax.lax.fori_loop(0, 52, body, 0.)
        return lg, -.5 * (lap + g @ g), .5 * (g @ g), lap
    return jax.jit(obs)
P = {k: parts(m) for k, m in models.items()}
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
print('rec check', sc['rec'][:3, 0], sc['rec'][300, 0])
for (bi, ri, ci) in [(60, 0, 0), (60, 2, 3)]:
    x = z['x'][ri, ci] % L
    # index of scored record: block bi, record ri -> row bi*5 + ri//2
    row = bi * 5 + ri // 2
    assert sc['rec'][row, ci] == bi * 10 + ri
    out, nat = S.arms((x / L)[None])
    V = ewald((x / L).reshape(1, 26, 2), False)[0]
    print('config', bi, ri, ci, 'V', V, 'native E', nat['E_native'])
    for k in KEYS:
        lg, tl, tg, lap = (float(v) for v in P[k](jnp.asarray(x)))
        E_stored = sc[k][row, ci, 1]; lw_stored = sc[k][row, ci, 0]
        E_kin = 1e6 * (tl + V / L) / 26
        E_grad = 1e6 * (tg + V / L) / 26  # not meaningful individually
        print(f'  {k:11s} log_model {lg:.6f} lw_scored {lw_stored:.6f}  E_scored {E_stored:.3f}  T_lap(uHa/e) {1e6*tl/26:.3f}  E_kin {E_kin:.3f}  diff {E_kin-E_stored:+.3f}  lap {lap:.5f} |g|^2 {2*tg:.5f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
