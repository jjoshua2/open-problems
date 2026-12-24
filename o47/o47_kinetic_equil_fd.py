#!/usr/bin/env python3
"""O-47 kinetic balance on equilibrated blocks, direct finite-difference derivatives of adjust_state.model at p.
Same quantities/output layout as o47_kinetic_equil.py (which uses forward-over-reverse jvp and is ~5x slower per config).
Central differences in bohr with Richardson extrapolation (h, h/2): lap log|psi| and grad log|psi|.
usage: python o47_o47... -> see args: rundir first_block block_stride record_stride [max_wall_s] [blocks_csv]
output rundir/kinetic_equil_fd_b<bs>r<rs>.npz"""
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
b0 = int(sys.argv[2]); bstride = int(sys.argv[3]); rstride = int(sys.argv[4])
maxwall = float(sys.argv[5]) if len(sys.argv) > 5 else 1500
blist = [int(v) for v in sys.argv[6].split(',')] if len(sys.argv) > 6 and sys.argv[6] else None
tag = sys.argv[7] if len(sys.argv) > 7 else f'b{bstride}r{rstride}'
L = np.sqrt(26 * np.pi) * 50
KEYS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
models = {k: jax.jit(AS.model(False, 50, k)) for k in KEYS}
I = np.eye(52)
def derivs(m, x, h):
    Y = np.vstack([x + h * I, x - h * I])
    l = np.asarray(m(jnp.asarray(Y))[1])
    lp, lm = l[:52], l[52:]
    l0 = float(m(jnp.asarray(x[None]))[1][0])
    lap = (lp + lm - 2 * l0).sum() / h**2
    g = (lp - lm) / (2 * h)
    return lap, g, l0
def rich(m, x, h=0.02):
    lap1, g1, l0 = derivs(m, x, h)
    lap2, g2, _ = derivs(m, x, h / 2)
    lap = (4 * lap2 - lap1) / 3
    g = (4 * g2 - g1) / 3
    gg = g @ g
    return l0, -.5 * (lap + gg), .5 * gg
outp = os.path.join(rd, f'kinetic_equil_fd_{tag}.npz')
def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)
store = {f'{k}_{q}': [] for k in KEYS for q in ['log', 'tl', 'tg']}
store.update(rec=[], V=[])
done_list = []
if os.path.exists(outp):
    z = np.load(outp); done_list = list(z['done_list'])
    for k in store: store[k] = list(z[k])
blocks = sorted(glob.glob(os.path.join(rd, 'block_*.npz')))
todo = blist if blist is not None else list(range(b0, len(blocks), bstride))
t0 = time.time()
print(f'[KINFD] {rd} blocks {len(blocks)} todo {len(todo)} done {len(done_list)}', flush=True)
for bi in todo:
    if bi in done_list: continue
    if time.time() - t0 > maxwall - 90:
        print('[WALL] stop', flush=True); break
    z = np.load(blocks[bi]); X = z['x']; R, C = X.shape[:2]
    for ri in range(0, R, rstride):
        row = {k: [] for k in store if k not in ('rec', 'V')}
        Vs = []
        for c in range(C):
            x = X[ri, c] % L
            Vs.append(float(ewald((x / L).reshape(1, 26, 2), False)[0]))
            for k in KEYS:
                lg, tl, tg = rich(models[k], x)
                row[f'{k}_log'].append(lg); row[f'{k}_tl'].append(tl); row[f'{k}_tg'].append(tg)
        for k in row: store[k].append(np.array(row[k]))
        store['V'].append(np.array(Vs)); store['rec'].append(np.full(C, bi * R + ri))
    done_list.append(bi)
    atomic_savez(outp, done_list=np.array(done_list), **{k: np.array(v) for k, v in store.items()})
    print(f'[KINFD] block {bi} done {len(done_list)}/{len(todo)} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', len(done_list), flush=True)
