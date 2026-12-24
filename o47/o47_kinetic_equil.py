#!/usr/bin/env python3
"""O-47 kinetic balance on equilibrated blocks, direct autodiff of adjust_state.model at the physical sample p.

For each arm k: T_lap = -1/2 (lap log|psi_k| + |grad log|psi_k||^2), T_grad = 1/2 |grad log|psi_k||^2 (Hartree, bohr),
and V = ewald. Samples p are direct |psi_shape|^2 draws, so each arm is reweighted by w = |psi_k(p)|^2/|psi_shape(p)|^2
= exp(2 (log|psi_k| - log|psi_shape|)) using the direct model log values.
Under the arm's own |psi_k|^2, <T_lap> = <T_grad>. Reports <T_lap>_k - <T_grad>_k in uHa/e (1e6/26).
usage: python o47_kinetic_equil.py rundir first_block block_stride [record_stride] [max_wall_s]
-> rundir/kinetic_equil_b<block_stride>r<record_stride>.npz (checkpointed per block)"""
import os, sys, time, glob, resource
try: open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception: pass
HERE = '/workspace/o47_marginal_start'
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[1:1] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import adjust_state as AS
from cell_eval import ewald
rd = sys.argv[1] if os.path.isabs(sys.argv[1]) else os.path.join(HERE, sys.argv[1])
b0 = int(sys.argv[2]); bstride = int(sys.argv[3])
rstride = int(sys.argv[4]) if len(sys.argv) > 4 else 5
maxwall = float(sys.argv[5]) if len(sys.argv) > 5 else 1500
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
outp = os.path.join(rd, f'kinetic_equil_b{bstride}r{rstride}.npz')
store = {f'{k}_{q}': [] for k in KEYS for q in ['log', 'tl', 'tg']}
store.update(rec=[], V=[])
done_list = []
if os.path.exists(outp):
    z = np.load(outp); done_list = list(z['done_list'])
    for k in store: store[k] = list(z[k])
blocks = sorted(glob.glob(os.path.join(rd, 'block_*.npz')))
todo = [bi for bi in range(b0, len(blocks), bstride)]
t0 = time.time()
print(f'[KINQ] {rd} blocks {len(blocks)} todo {len(todo)} done {len(done_list)}', flush=True)
for bi in todo:
    if bi in done_list: continue
    if time.time() - t0 > maxwall - 120:
        print('[WALL] stop', flush=True); break
    z = np.load(blocks[bi]); X = z['x']; R, C = X.shape[:2]
    for ri in range(0, R, rstride):
        row = {k: [] for k in store if k not in ('rec', 'V')}
        Vs = []
        for c in range(C):
            x = X[ri, c] % L
            Vs.append(float(ewald((x / L).reshape(1, 26, 2), False)[0]))
            xj = jnp.asarray(x)
            for k in KEYS:
                lg, tl, tg = (float(v) for v in P[k](xj))
                row[f'{k}_log'].append(lg); row[f'{k}_tl'].append(tl); row[f'{k}_tg'].append(tg)
        for k in row: store[k].append(np.array(row[k]))
        store['V'].append(np.array(Vs)); store['rec'].append(np.full(C, bi * R + ri))
    done_list.append(bi)
    atomic_savez(outp, done_list=np.array(done_list), **{k: np.array(v) for k, v in store.items()})
    print(f'[KINQ] block {bi} done {len(done_list)}/{len(todo)} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', len(done_list), flush=True)
