#!/usr/bin/env python3
"""O-47: rescore recorded direct |psi_shape|^2 samples with the jet arms at the correct input point.
The jet machinery (score_arms.Scorer.arms) takes the flow INPUT x and returns arm values/energies of the physical
wavefunction at y = flow(x). Recorded samples p are physical positions, so the input must be x = flow^{-1}(p).
The original scores_s*.npz passed p directly, i.e. evaluated the arms at flow(p).
usage: python o47_rescore_preimage.py rundir stride [max-wall-s]  -> rundir/scores_pre_s<stride>.npz (checkpointed)"""
import os, sys, time, glob, resource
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
import adjust_features as af
import cell_bank as cb
rd = sys.argv[1] if os.path.isabs(sys.argv[1]) else os.path.join(HERE, sys.argv[1])
stride = int(sys.argv[2]) if len(sys.argv) > 2 else 2
maxwall = float(sys.argv[3]) if len(sys.argv) > 3 else 1200
S = SA.Scorer(); L = S.L
KEYS = SA.KEYS
mshape = jax.jit(AS.model(False, 50, 'shape'))
def fwd(x): return af.flow(np.asarray(x).reshape(-1, 26, 2), False)
def inv(y):
    """Invert the 16-step flow step by step (each step x = target - field(x)/8 by fixed-point iteration)."""
    y = np.asarray(y).reshape(-1, 26, 2); x = y.copy()
    for step in range(16):
        for it in range(300):
            xn = y - cb.tensor(False)(x, np.zeros((len(x), 52)))[0].reshape(x.shape) / 8
            if np.abs(xn - x).max() < 1e-15:
                x = xn; break
            x = xn
        y = x.copy()
    return x
def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)
outp = os.path.join(rd, f'scores_pre_s{stride}.npz')
store = {k: [] for k in KEYS}; store.update(log_native_pre=[], rec=[], logshape=[], inv_resid=[])
done = 0
if os.path.exists(outp):
    z = np.load(outp); done = int(z['done_blocks'])
    for k in store: store[k] = list(z[k])
blocks = sorted(glob.glob(os.path.join(rd, 'block_*.npz')))
t0 = time.time()
print(f'[PRE] {rd} blocks {len(blocks)} done {done}', flush=True)
for bi in range(done, len(blocks)):
    if time.time() - t0 > maxwall - 60:
        print('[WALL] stop', flush=True); break
    z = np.load(blocks[bi]); X = z['x']; R, C = X.shape[:2]
    for ri in range(0, R, stride):
        P = (X[ri] % L) / L
        Xp = inv(P)
        res = np.abs(fwd(Xp)[0] - P.reshape(-1, 26, 2)).max()
        out, nat = S.arms(Xp.reshape(-1, 52))
        for k in KEYS: store[k].append(out[k])
        store['log_native_pre'].append(nat['log_native']); store['inv_resid'].append(res)
        store['logshape'].append(np.asarray(mshape(jnp.asarray(X[ri] % L))[1]))
        store['rec'].append(np.full(C, bi * R + ri))
    done = bi + 1
    atomic_savez(outp, done_blocks=done, **{k: np.array(v) for k, v in store.items()})
    print(f'[PRE] block {bi+1}/{len(blocks)} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', done, flush=True)
