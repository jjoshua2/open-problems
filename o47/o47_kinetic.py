#!/usr/bin/env python3
"""O-47 kinetic balance (fixed 2026-12-24).

Why the 2026-12-23 version missed the stored arm energies: it compared T_lap (kinetic only, and without the
1e6/26 uHa/e conversion) with the stored local energy E = T + V. With V = ewald(x/L) added and converted,
E_direct = 1e6 (T_lap + V/L)/26 of adjust_state.model still differs from the stored jet-based arm energy by
a configuration-dependent -45..+70 uHa/e, although finite differences of the autograd gradient reproduce
T_lap exactly and the native state reproduces its stored energy exactly. The direct value is the exact
kinetic energy of the evaluated frozen arm; the stored jet value is kept as a cross-check.

For each arm: T_lap = -1/2 (lap log|psi| + |grad log|psi||^2), T_grad = 1/2 |grad log|psi||^2 (bohr, Hartree),
on recorded direct |psi_shape|^2 samples. Under the arm's own |psi|^2, <T_lap> = <T_grad>; on shape samples
both are reweighted by w = |psi_arm|^2/|psi_shape|^2. Checkpointed per block."""
import os, sys, json, time, glob, argparse, resource
try:
    open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception:
    pass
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
from cell_eval import ewald

ap = argparse.ArgumentParser()
ap.add_argument('--rundir', required=True)
ap.add_argument('--stride', type=int, default=10)
ap.add_argument('--max-wall-s', type=float, default=2400)
a = ap.parse_args()
rd = a.rundir if os.path.isabs(a.rundir) else os.path.join(HERE, a.rundir)
L = np.sqrt(26 * np.pi) * 50
KEYS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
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
        gg = g @ g
        return lg, -.5 * (lap + gg), .5 * gg
    return jax.jit(obs)
P = {k: parts(m) for k, m in models.items()}

def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)

outp = os.path.join(rd, f'kinetic_s{a.stride}.npz')
store = {f'{k}_{q}': [] for k in KEYS for q in ['log', 'tl', 'tg']}
store.update(rec=[], chain=[], V=[])
done = 0
if os.path.exists(outp):
    z = np.load(outp); done = int(z['done_blocks'])
    for k in store: store[k] = list(z[k])
blocks = sorted(glob.glob(os.path.join(rd, 'block_*.npz')))
t0 = time.time()
print(f'[KIN] {rd} blocks {len(blocks)} done {done}', flush=True)
for bi in range(done, len(blocks)):
    if time.time() - t0 > a.max_wall_s - 180:
        print('[WALL] stop', flush=True); break
    z = np.load(blocks[bi]); X = z['x']; R, C = X.shape[:2]
    for ri in range(0, R, a.stride):
        row = {k: [] for k in store if k not in ('rec', 'chain', 'V')}
        Vs = []
        for c in range(C):
            x = X[ri, c] % L
            Vs.append(ewald((x / L).reshape(1, 26, 2), False)[0])
            xj = jnp.asarray(x)
            for k in KEYS:
                lg, tl, tg = (float(v) for v in P[k](xj))
                row[f'{k}_log'].append(lg); row[f'{k}_tl'].append(tl); row[f'{k}_tg'].append(tg)
        for k in row: store[k].append(np.array(row[k]))
        store['V'].append(np.array(Vs))
        store['rec'].append(np.full(C, bi * R + ri)); store['chain'].append(np.arange(C))
    done = bi + 1
    atomic_savez(outp, done_blocks=done, **{k: np.array(v) for k, v in store.items()})
    print(f'[KIN] block {bi+1}/{len(blocks)} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', done, flush=True)
