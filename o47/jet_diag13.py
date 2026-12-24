#!/usr/bin/env python3
"""O-47: on the 24 kinetic_s10 configs of all_uniform (blocks 0-2, record 0), compare
 direct Laplacian-form local energy at p, jet arm energy scored at input = preimage(p) (same physical point p),
 and jet arm energy scored at input = p (stored; this is the arm at flow(p)). Also log weights."""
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
import adjust_features as af
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
KEYS = SA.KEYS
S = SA.Scorer()
M = {k: jax.jit(AS.model(False, 50, k)) for k in KEYS}
st = state(False, 50, False)
def fwd(x): return af.flow(np.asarray(x).reshape(-1, 26, 2), False)
def inv(y):
    y = np.asarray(y).reshape(-1, 26, 2); x = y.copy()
    for it in range(500):
        x = x - (fwd(x)[0] - y)
    return x
kin = np.load(os.path.join(HERE, 'runs/all_uniform/kinetic_s10.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
res = {k: {q: [] for q in ['dir', 'jet_x', 'jet_p', 'lw_x', 'lw_p', 'logm', 'tg']} for k in KEYS}
nat_ln = []
for b in range(3):
    bi = b  # block index; kinetic record = bi*10
    z = np.load(os.path.join(HERE, f'runs/all_uniform/block_{bi:03d}.npz'))
    P = (z['x'][0] % L) / L          # (8,52)
    assert np.all(kin['rec'][b] == bi * 10)
    X = inv(P).reshape(8, 52)
    outx, natx = S.arms(X)
    outp, natp = S.arms(P)
    lnat_x = np.array([float(st(jnp.asarray(q))[1]) for q in X])
    srow = np.where(sc['rec'][:, 0] == bi * 10)[0][0]
    for k in KEYS:
        Ed = 1e6 * (kin[f'{k}_tl'][b] + kin['V'][b] / L) / 26
        res[k]['dir'].append(Ed)
        res[k]['jet_x'].append(outx[k][:, 1]); res[k]['jet_p'].append(outp[k][:, 1])
        res[k]['lw_x'].append(outx[k][:, 0] - 2 * lnat_x); res[k]['lw_p'].append(sc[k][srow, :, 0] - 2 * sc['log_native'][srow])
        res[k]['logm'].append(np.asarray(M[k](jnp.asarray(P * L))[1]))
        res[k]['tg'].append(1e6 * (kin[f'{k}_tg'][b] + kin['V'][b] / L) / 26)
        assert np.max(np.abs(sc[k][srow, :, 1] - outp[k][:, 1])) < 1e-9
    nat_ln.append(lnat_x)
R = {k: {q: np.concatenate(v) for q, v in d.items()} for k, d in res.items()}
np.savez(os.path.join(HERE, 'o47/jet_diag13.npz'), **{f'{k}_{q}': R[k][q] for k in KEYS for q in R[k]})
print('n =', len(R['base']['dir']))
for k in KEYS:
    d = R[k]
    print(f'{k:11s} direct {d["dir"].mean():.3f}  jet(preimage) {d["jet_x"].mean():.3f}  jet(p)=stored {d["jet_p"].mean():.3f} | '
          f'direct-jet_x: mean {np.mean(d["dir"]-d["jet_x"]):+.3f} sd {np.std(d["dir"]-d["jet_x"]):.3f} | direct-stored: mean {np.mean(d["dir"]-d["jet_p"]):+.3f} sd {np.std(d["dir"]-d["jet_p"]):.3f}')
    off_x = d['lw_x'] - 2 * d['logm']; off_p = d['lw_p'] - 2 * d['logm']
    print(f'            lw_x - 2 logmodel: sd {off_x.std():.2e} ; lw_stored - 2 logmodel: sd {off_p.std():.2e}')
# reweighted arm energies with model weights (direct) vs jet weights
def wavg(lw, E):
    w = np.exp(lw - lw.max()); return float((w * E).sum() / w.sum())
print('reweighted arm energies (uHa/e), weights relative to shape:')
for k in KEYS:
    lwm = 2 * (R[k]['logm'] - R['shape']['logm'])
    lwj_x = R[k]['lw_x'] - R['shape']['lw_x']
    lwj_p = R[k]['lw_p'] - R['shape']['lw_p']
    print(f'  {k:11s} direct-lap {wavg(lwm, R[k]["dir"]):.3f}  direct-grad {wavg(lwm, R[k]["tg"]):.3f}  jet_x {wavg(lwj_x, R[k]["jet_x"]):.3f}  stored {wavg(lwj_p, R[k]["jet_p"]):.3f}   max|lw model - lw jet_x| {np.abs(lwm-lwj_x).max():.2e}  max|lw model - lw stored| {np.abs(lwm-lwj_p).max():.3f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
