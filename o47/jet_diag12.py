#!/usr/bin/env python3
"""O-47: direct autodiff kinetic energy of the pure n-step transported native state, psi_n(y) = psi_native(flow_n^{-1}(y)),
compared with the jet pure-transport energy, step by step. Also Jacobian-factor variants psi_n * det(dx/dy)^a."""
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
import cell_bank as cb
import score_arms as SA
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
st = state(False, 50, False)
# JAX version of the flow field: reuse the field defined inside cell_state by reconstructing from cell_state source is hard;
# instead use jax finite? No: differentiate through numpy inverse is impossible. Build inverse with custom jvp using jax jacfwd of a jax flow.
# The jax flow: cell_state forward uses 'field'. Extract it by rebuilding? Use numerical? Use jax.pure_callback? Derivatives through callback impossible.
# Simplest: implement the gaussian field in jax exactly as cell_state does.
from cell_bank import geometry
from common import par
A = geometry(False)[0]
ii, jj = np.triu_indices(26, 1)
shifts = np.array([(a, b) for a in range(-2, 3) for b in range(-2, 3)]) @ A
alpha = 4 * np.pi ** 2 * np.array([.65, 1., 1.6, 2.5, 4., 6.5])
def field(x):
    z = x.reshape(26, 2)
    d = z[ii] - z[jj]
    d = d - jnp.round(d @ jnp.linalg.inv(A).T) @ A
    v = d[:, None, :] + shifts
    t = jnp.sum(v * v, axis=-1)
    w = -jnp.pi / 156 * (jnp.exp(-alpha * t[:, :, None]) @ par)
    u = jnp.sum(w[:, :, None] * v, axis=1)
    return jnp.zeros((26, 2)).at[ii].add(u).at[jj].add(-u).ravel()
def fwd_n(x, n):
    return jax.lax.fori_loop(0, n, lambda i, z: z + field(z) / 8, x)
def make_inverse(n):
    @jax.custom_jvp
    def inverse(y):
        def invert(i, target):
            def step(t):
                k, x, _ = t
                xn = target - field(x) / 8
                return k + 1, xn, jnp.max(jnp.abs(xn - x))
            _, v, err = jax.lax.while_loop(lambda s: (s[0] < 160) & (s[2] > 2.e-15), step, (0, target, jnp.array(1.)))
            return v
        return jax.lax.fori_loop(0, n, invert, y)
    @inverse.defjvp
    def inv_jvp(primals, tangents):
        x = inverse(primals[0])
        return x, jnp.linalg.solve(jax.jacfwd(lambda q: fwd_n(q, n))(x), tangents[0])
    return inverse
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
c = 1e6 / (26 * L * L)
# sanity: jax field vs C++ field
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
for (bi, ri, ci) in [(60, 0, 0)]:
    p = (z['x'][ri, ci] % L) / L
    xu = p[None]
    dcpp = cb.tensor(False)(xu.reshape(1, 26, 2), np.zeros((1, 52)))[0].reshape(52)
    print('field jax vs C++ max diff', np.abs(np.asarray(field(jnp.asarray(p))) - dcpp).max())
    sN, lgN, EN, GN = S.native(xu)
    Vx = ewald(xu.reshape(1, 26, 2), False)[0]
    rows = np.column_stack([EN, [Vx], xu, GN])
    x, u = cb.positions(rows, 26)
    y = x.copy(); R = u[:, :, None].copy(); v = u.copy(); div = 0.; ld = 0.
    print(f'cfg {ri} {ci}')
    for i in range(1, 17):
        d, H, T = cb.tensor(False)(y, v)
        Jm = np.eye(52) + H / 8
        ld += np.linalg.slogdet(Jm)[1]
        inv = np.linalg.inv(Jm)
        div += -np.einsum('nij,nij->n', inv, T) / 8
        R = inv @ R; v = cb.mul(Jm, v)
        y = y + d.reshape(y.shape) / 8
        if i not in (1, 2, 4, 8, 16): continue
        Vy = ewald(y, False)[0]
        Ej = EN[0] + 1e6 * (Vy - Vx) / (26 * L) + 0.5 * c * float((div - cb.dot(u, u) + cb.dot(R[:, :, 0], R[:, :, 0]))[0])
        inverse = make_inverse(i)
        for a in (0.0,):
            def logf(yy, inverse=inverse, a=a, i=i):
                xx = inverse(yy)
                val = st(xx)[1]
                if a != 0.0:
                    val = val - a * jnp.linalg.slogdet(jax.jacfwd(lambda q: fwd_n(q, i))(xx))[1]
                return val
            lg, g, lap = (np.asarray(q) for q in parts_unit(logf)(jnp.asarray(y.reshape(52))))
            Ed = c * (-.5 * (lap + g @ g)) + 1e6 * Vy / L / 26
            # gradient check: transported gradient J^-T u
            print(f'  n={i:2d} a={a:+.1f} direct {Ed:.4f}  jet {Ej:.4f}  direct-jet {Ed-Ej:+.4f}   lap {lap:.3f} g2 {g@g:.3f} log {lg:.5f}')
        # also gradient-form direct
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
