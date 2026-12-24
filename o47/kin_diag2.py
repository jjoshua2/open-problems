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
from cell_eval import ewald, state
L = np.sqrt(26 * np.pi) * 50
def lap_ops(logf):
    g1 = jax.grad(logf)
    def jvp_loop(z):
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (z,), (e,))
            return acc + hv[i]
        return jax.lax.fori_loop(0, 52, body, 0.)
    def hess_trace(z):
        return jnp.trace(jax.hessian(logf)(z))
    def fd(z, h):
        acc = 0.
        for i in range(52):
            e = np.zeros(52); e[i] = h
            acc += (g1(z + e)[i] - g1(z - e)[i]) / (2 * h)
        return acc
    return g1, jvp_loop, hess_trace, fd
st = state(False, 50, False)
nat_log = lambda u: st(u)[1]
g1n, jn, hn, fdn = lap_ops(nat_log)
jn = jax.jit(jn); hn = jax.jit(hn); g1n_j = jax.jit(g1n)
m = AS.model(False, 50, 'shape')
arm_log = lambda z: m(z[None])[1][0]
g1a, ja, ha, fda = lap_ops(arm_log)
ja = jax.jit(ja); ha = jax.jit(ha); g1a_j = jax.jit(g1a)
S = SA.Scorer()
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
for (bi, ri, ci) in [(60, 0, 0), (60, 2, 3)]:
    x = z['x'][ri, ci] % L
    u = x / L
    row = bi * 5 + ri // 2
    out, nat = S.arms(u[None])
    V = ewald(u.reshape(1, 26, 2), False)[0]
    gn = np.asarray(g1n_j(jnp.asarray(u)))
    lj, lh = float(jn(jnp.asarray(u))), float(hn(jnp.asarray(u)))
    lf = float(fdn(jnp.asarray(u), 1e-5))
    En = lambda lap, g: 1e6 * (-.5 * (lap + g @ g) / L**2 + V / L) / 26
    print(f'cfg {ri},{ci}: native scored {float(nat["E_native"][0]):.3f} | jvp-loop {En(lj,gn):.3f} hess {En(lh,gn):.3f} fd {En(lf,gn):.3f} | laps unit: jvp {lj:.6f} hess {lh:.6f} fd {lf:.6f}', flush=True)
    ga = np.asarray(g1a_j(jnp.asarray(x)))
    lj, lh = float(ja(jnp.asarray(x))), float(ha(jnp.asarray(x)))
    lf = float(fda(jnp.asarray(x), 1e-5 * L))
    Ea = lambda lap, g: 1e6 * (-.5 * (lap + g @ g) + V / L) / 26
    print(f'    shape scored {sc["shape"][row,ci,1]:.3f} | jvp-loop {Ea(lj,ga):.3f} hess {Ea(lh,ga):.3f} fd {Ea(lf,ga):.3f} | laps bohr: jvp {lj:.6e} hess {lh:.6e} fd {lf:.6e}; log shape {float(arm_log(jnp.asarray(x))):.5f} stored {sc["logshape"][row,ci]:.5f}', flush=True)
    print(f'    base scored {sc["base"][row,ci,1]:.3f}', flush=True)
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
