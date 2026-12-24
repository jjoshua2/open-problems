#!/usr/bin/env python3
"""O-47: split the direct-vs-jet gap into the |grad|^2 (gradient) part and the Laplacian part, with consistent coordinates."""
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
from cell_eval import ewald
L = np.sqrt(26 * np.pi) * 50
KEYS = SA.KEYS
S = SA.Scorer()
M = {k: AS.model(False, 50, k) for k in KEYS}
def parts(logf):
    g1 = jax.grad(logf)
    def obs(z):
        g = g1(z)
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        return logf(z), g, jax.lax.fori_loop(0, 52, body, 0.)
    return jax.jit(obs)
P = {k: parts(lambda z, k=k: M[k](z[None])[1][0]) for k in KEYS}
def fwd(x): return af.flow(np.asarray(x).reshape(1, 26, 2), False)
def inv(y):
    y = np.asarray(y).reshape(1, 26, 2); x = y.copy()
    for it in range(500):
        x = x - (fwd(x)[0] - y)
    return x
c = 1e6 / (26 * L * L)   # uHa/e per unit of (derivative^2 in unit coords)
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 2, 3), (60, 4, 5)]:
    p = (z['x'][ri, ci] % L) / L
    row = bi * 5 + ri // 2
    xp = inv(p).reshape(52)
    Vp = ewald(p.reshape(1, 26, 2), False)[0]
    outx, _ = S.arms(xp[None])
    print(f'cfg {ri} {ci}: V(p) {Vp:.6f}')
    for k in KEYS:
        lg, g, lap = (np.asarray(v) for v in P[k](jnp.asarray(p * L)))
        g2 = float(g @ g) * L * L          # unit-coordinate |grad|^2
        lap_u = float(lap) * L * L         # unit-coordinate laplacian
        Edir = 1e6 * (-.5 * (lap + g @ g) + Vp / L) / 26
        Ej_p = sc[k][row, ci, 1]           # jet at input p  -> wavefunction at flow(p)
        Ej_x = outx[k][0, 1]               # jet at input preimage -> wavefunction at p
        # kinetic part of jet energy at p: E - V(p)/L converted
        Tj_x = Ej_x - 1e6 * (Vp / L) / 26
        # if jet used Laplacian form: lap_implied = -2 T - g2
        lap_impl = -2 * Tj_x / c - g2
        # if jet used gradient form: T = +1/2 g2 -> predicted
        Egrad = c * 0.5 * g2 + 1e6 * (Vp / L) / 26
        print(f'  {k:11s} direct(p) {Edir:.4f}  jet(input preimage) {Ej_x:.4f}  gap {Edir-Ej_x:+.4f} | jet(input p)=stored {Ej_p:.4f} | '
              f'lap_direct(unit) {lap_u:.6f} lap_implied_if_lapform {lap_impl:.6f} diff {lap_u-lap_impl:+.6f} | g2 {g2:.6f} | gradform(p) {Egrad:.4f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
