#!/usr/bin/env python3
"""O-47: are the stored jet arm values/energies attached to the flow image of the sampled point?"""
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
PNU = parts(lambda z: st(z)[1])
def fwd(x):
    return af.flow(np.asarray(x).reshape(1, 26, 2), False)
def inv(y):
    x = np.asarray(y).reshape(1, 26, 2).copy()
    for it in range(500):
        fx, _, _ = fwd(x)
        x = x - (fx - np.asarray(y).reshape(1, 26, 2))
    return x
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 2, 3), (60, 4, 5)]:
    p = (z['x'][ri, ci] % L) / L
    row = bi * 5 + ri // 2
    yf, J, ld = fwd(p)          # flow image of the sampled point
    xp = inv(p)                 # preimage of the sampled point
    print(f'cfg {ri} {ci}: logshape stored {sc["logshape"][row,ci]:.9f}  model shape(p) {float(M["shape"](jnp.asarray((p*L)[None]))[1][0]):.9f}  log_native stored {sc["log_native"][row,ci]:.9f}  native(p) {float(st(jnp.asarray(p))[1]):.9f}')
    print(f'   ld(p) {ld[0]:.6e}  |flow(p)-p| {np.abs(yf-p.reshape(1,26,2)).max():.3e}  |preimage-p| {np.abs(xp-p.reshape(1,26,2)).max():.3e}')
    outp, natp = S.arms(p[None])
    outy, naty = S.arms(yf.reshape(1, 52))
    outx, natx = S.arms(xp.reshape(1, 52))
    for nm, q in [('p', p), ('flow(p)', yf.reshape(52)), ('preimage', xp.reshape(52))]:
        o, n = S.arms(np.asarray(q)[None])
        Z = o['_native_lw_base'][0]
        print(f'   arms at {nm:9s}: native E {float(n["E_native"][0]):.4f}  Z(ld+2f_old, E_base) {Z[0]:.6f} {Z[1]:.4f}  ' + '  '.join(f'{k}:{o[k][0,0]:.6f}/{o[k][0,1]:.3f}' for k in KEYS))
    for k in KEYS:
        print(f'   stored {k:11s} lw {sc[k][row,ci,0]:.6f} E {sc[k][row,ci,1]:.4f}   log model(flow(p)) {float(M[k](jnp.asarray((yf*L).reshape(1,52)))[1][0]):.6f}  log model(p) {float(M[k](jnp.asarray((p*L)[None]))[1][0]):.6f}')
    # direct energies at flow(p): laplacian form of the model, V at flow(p)
    for nm, q in [('flow(p)', yf), ('preimage', xp)]:
        q = np.asarray(q).reshape(52)
        V = ewald(q.reshape(1, 26, 2), False)[0]
        o, n = S.arms(q[None])
        for k in KEYS:
            lg, g, lap = (np.asarray(v) for v in P[k](jnp.asarray(q * L)))
            EL = 1e6 * (-.5 * (lap + g @ g) + V / L) / 26
            print(f'   direct at {nm:9s} {k:11s} E_lap {EL:.4f}  arms E {o[k][0,1]:.4f}  diff {EL-o[k][0,1]:+.4f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
