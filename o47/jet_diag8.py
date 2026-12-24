#!/usr/bin/env python3
"""O-47: gradient check with consistent coordinates, and per-step anatomy of the jet energy for the base arm."""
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
import adjust_plan as ap
import cell_bank as cb
import residual_readout as rd
from cell_eval import ewald
L = np.sqrt(26 * np.pi) * 50
KEYS = SA.KEYS
S = SA.Scorer()
M = {k: AS.model(False, 50, k) for k in KEYS}
G = {k: jax.jit(jax.grad(lambda zz, k=k: M[k](zz[None])[1][0])) for k in KEYS}
def fwd(x): return af.flow(np.asarray(x).reshape(1, 26, 2), False)
def inv(y):
    y = np.asarray(y).reshape(1, 26, 2); x = y.copy()
    for it in range(500):
        x = x - (fwd(x)[0] - y)
    return x
def jet_grad(xin, k):
    """gradient (unit coords) of arm k at physical point flow(xin), from the jet at input xin."""
    xx = np.asarray(xin).reshape(1, 26, 2)
    u = np.asarray(jax.jit(jax.jacfwd(lambda q: S.st(q)[1]))(jnp.asarray(xx[0]))).reshape(1, 52)
    F, Gj, J, ld = af.jet(xx, False, 50)
    b, c = S.D[k]
    v16 = rd.arm(16, 50)
    uu = F @ b - c; vv, gg = ap.cap(uu)
    grad = u + Gj[:, :, 64:74] @ v16 + gg[:, None] * (Gj @ b)
    return np.linalg.solve(J.transpose(0, 2, 1), grad[:, :, None])[:, :, 0][0], u[0]
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 4, 5)]:
    p = (z['x'][ri, ci] % L) / L
    xp = inv(p).reshape(52)
    yf = fwd(p)[0].reshape(52)
    print(f'cfg {ri} {ci}')
    for k in KEYS:
        gj_p, _ = jet_grad(p, k)       # jet says: gradient at flow(p)
        ga_yf = np.asarray(G[k](jnp.asarray(yf * L))) * L
        ga_p = np.asarray(G[k](jnp.asarray(p * L))) * L
        gj_x, _ = jet_grad(xp, k)      # jet says: gradient at p
        print(f'  {k:11s} |jetgrad(input p) - autodiff(flow(p))| {np.abs(gj_p-ga_yf).max():.3e} | |jetgrad(input preimage) - autodiff(p)| {np.abs(gj_x-ga_p).max():.3e} | |jetgrad(input p) - autodiff(p)| {np.abs(gj_p-ga_p).max():.3e} | |g| {np.abs(ga_p).max():.3f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
