#!/usr/bin/env python3
"""O-47: per-step anatomy of the jet kinetic energy for the 16-step flow, compared with direct autodiff
of the partially transported native state (pure transport, no amplitude) and of the old-16 state.
Also tests the Jacobian-determinant hypothesis: psi_jet(y) = psi_model(y) * det(dx/dy)^a."""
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
import cell_bank as cb, adjust_state as AS
import score_arms as SA
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
st = state(False, 50, False)
def parts_unit(f):
    g1 = jax.grad(f)
    def obs(z):
        g = g1(z)
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        return f(z), g, jax.lax.fori_loop(0, 52, body, 0.)
    return jax.jit(obs)
# partial inverse flows (unit coords), custom jvp like cell_state
def make_inverse(n):
    def field(x):
        d, H, T = None, None, None
        return x
    return n
PN = parts_unit(lambda z: st(z)[1])
mb = AS.model(False, 50, 'base')
PB = parts_unit(lambda z: mb((z * L)[None])[1][0])
c = 1e6 / (26 * L * L)
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 4, 5)]:
    p = (z['x'][ri, ci] % L) / L
    xu = p[None]
    sN, lgN, EN, GN = S.native(xu)
    Vx = ewald(xu.reshape(1, 26, 2), False)[0]
    rows = np.column_stack([EN, [Vx], xu, GN])
    x, u = cb.positions(rows, 26)
    # manual step loop replicating cb.group, printing cumulative jet energy of pure transport
    y = x.copy(); R = np.concatenate([u[:, :, None], np.zeros((1, 52, 0))], axis=2); v = u.copy()
    ld = 0.; div = 0.; E_prev = EN[0]
    print(f'cfg {ri} {ci}: n=0 native E {EN[0]:.4f}')
    for i in range(1, 17):
        d, H, T = cb.tensor(False)(y, v)
        Jm = np.eye(52) + H / 8
        sg, ell = np.linalg.slogdet(Jm); ld += ell
        inv = np.linalg.inv(Jm)
        ddiv = -np.einsum('nij,nij->n', inv, T) / 8
        div += ddiv
        R = inv @ R
        v = cb.mul(Jm, v)
        y = y + d.reshape(y.shape) / 8
        Ej = EN[0] + 1e6 * (ewald(y, False)[0] - Vx) / (26 * L) + c * 0.5 * 0 + (1e6 / (52 * L * L)) * (div - cb.dot(u, u) + cb.dot(R[:, :, 0], R[:, :, 0]))[0]
        # direct: partially transported native at y: log = native(inverse_i(y)); use inverse via fixed point of the i-step map
        xx = y.copy()
        for it in range(300):
            yy = xx.copy()
            for k in range(i):
                dd, _, _ = cb.tensor(False)(yy, np.zeros((1, 52)))
                yy = yy + dd.reshape(yy.shape) / 8
            xx = xx - (yy - y)
        lg, g, lap = (np.asarray(q) for q in PN(jnp.asarray(xx.reshape(52))))
        # log of transported native at physical point y equals native(preimage) (no Jacobian factor), gradient/laplacian by autodiff through... PN differentiates wrt its argument = preimage coords.
        # so differentiate native(inverse_i(y)) wrt y using jax instead:
        print(f'  n={i:2d} jet pure-transport E {Ej:.4f}  ld {float(np.ravel(ld)[0]):.5f} div {float(np.ravel(div)[0]):.5f}  |R0|^2 {cb.dot(R[:, :, 0], R[:, :, 0])[0]:.4f} |u|^2 {cb.dot(u, u)[0]:.4f}  inverse residual {np.abs(yy-y).max():.1e}')
    # base arm at flow(p): compare with model including Jacobian factors
    yb = y.reshape(52)
    lg, g, lap = (np.asarray(q) for q in PB(jnp.asarray(yb)))
    Vb = ewald(yb.reshape(1, 26, 2), False)[0]
    Edir = c * (-.5 * (lap + g @ g)) + 1e6 * Vb / L / 26
    print(f'  base model direct at flow(p) {Edir:.4f}; stored base {cb.cost(cb.group(x, u, rows[:, 0], np.zeros(1), False, 50, [16])[1][0][0], cb.features(x, False, 50)[0], cb.group(x, u, rows[:, 0], np.zeros(1), False, 50, [16])[1][0][1], cb.group(x, u, rows[:, 0], np.zeros(1), False, 50, [16])[1][0][2], cb.vector(50, 16, "old"))[0,1]:.4f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
