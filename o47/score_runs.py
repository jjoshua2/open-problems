#!/usr/bin/env python3
"""Score recorded configurations of sampler.py runs with the frozen ADJUST arms. Checkpointed per chunk."""
import os, sys, json, time, glob, argparse, resource
try:
    open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception:
    pass
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[1:1] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np, jax
import score_arms as SA

def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)

ap = argparse.ArgumentParser()
ap.add_argument('--rundir', required=True)
ap.add_argument('--stride', type=int, default=1)
ap.add_argument('--chunk', type=int, default=16)
ap.add_argument('--max-wall-s', type=float, default=2500)
a = ap.parse_args()
rd = a.rundir if os.path.isabs(a.rundir) else os.path.join(HERE, a.rundir)
t0 = time.time()
S = SA.Scorer()
L = S.L
outp = os.path.join(rd, f'scores_s{a.stride}.npz')
keys = SA.KEYS
done_blocks = 0
store = {k: [] for k in keys}
store.update(sign=[], log_native=[], rec=[], chain=[], logshape=[])
if os.path.exists(outp):
    z = np.load(outp)
    done_blocks = int(z['done_blocks'])
    for k in store: store[k] = list(z[k])
blocks = sorted(glob.glob(os.path.join(rd, 'block_*.npz')))
print(f'[SCORE] {rd} blocks available {len(blocks)} done {done_blocks}', flush=True)
import adjust_state as AS
import jax.numpy as jnp
mshape = jax.jit(AS.model(False, 50, 'shape'))
for bi in range(done_blocks, len(blocks)):
    if time.time() - t0 > a.max_wall_s - 120:
        print('[WALL] stop', flush=True); break
    z = np.load(blocks[bi])
    X = z['x']  # (records, chains, 52) bohr
    R, C = X.shape[:2]
    for ri in range(0, R, a.stride):
        xu = (X[ri] % L) / L
        out, nat = S.arms(xu)
        for k in keys: store[k].append(out[k])
        store['sign'].append(nat['sign']); store['log_native'].append(nat['log_native'])
        store['logshape'].append(np.asarray(mshape(jnp.asarray(X[ri] % L))[1]))
        store['rec'].append(np.full(C, bi * R + ri)); store['chain'].append(np.arange(C))
    done_blocks = bi + 1
    atomic_savez(outp, done_blocks=done_blocks, **{k: np.array(v) for k, v in store.items()})
    print(f'[SCORE] block {bi+1}/{len(blocks)} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', done_blocks, flush=True)
