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
S = SA.Scorer()
st = state(False, 50, False)
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
KEYS = SA.KEYS
M = {k: AS.model(False, 50, k) for k in KEYS}
def lap_of(f):
    g1 = jax.grad(f)
    def lap(zz):
        def body(i, acc):
            e = jnp.zeros(52).at[i].set(1.)
            _, hv = jax.jvp(g1, (zz,), (e,))
            return acc + hv[i]
        return jax.lax.fori_loop(0, 52, body, 0.)
    return jax.jit(g1), jax.jit(lap)
for (bi, ri, ci) in [(60, 0, 0), (60, 4, 5)]:
    p = z['x'][ri, ci] % L
    row = bi * 5 + ri // 2
    y = (p / L).reshape(1, 26, 2)
    xpre, J, ld = af.flow(y, False)   # if flow were the inverse? just a probe
    print('cfg', ri, ci, 'flow(y)-y max', np.abs(xpre - y).max())
    # invert numerically: find x with flow(x) = y by fixed point iteration of inverse steps is inside model; use scipy-free iteration
    # forward flow
    xx = y.copy()
    # invert by iterating the inverse map: use jax inverse via model internals not exposed; do Newton-free: iterate x <- x - (flow(x)-y) approx
    x = y.copy()
    for it in range(200):
        fx, _, _ = af.flow(x, False)
        x = x - (fx - y)
    fx, _, _ = af.flow(x, False)
    print('  inverse residual', np.abs(fx - y).max(), ' |x - y|', np.abs(x - y).max())
    Vp = ewald(y.reshape(1, 26, 2), False)[0]; Vx = ewald(x.reshape(1, 26, 2), False)[0]
    print('  V(p)', Vp, 'V(preimage)', Vx, ' native log at preimage', float(st(jnp.asarray(x[0]))[1]), 'native log at p', float(st(jnp.asarray(y[0]))[1]), 'stored log_native', sc['log_native'][row, ci])
    out, nat = S.arms(y.reshape(1, 52))
    outx, natx = S.arms(x.reshape(1, 52))
    for k in KEYS:
        g1, lap = lap_of(lambda zz, k=k: M[k](zz[None])[1][0])
        g = np.asarray(g1(jnp.asarray(p))); lp = float(lap(jnp.asarray(p)))
        Ep = 1e6 * (-.5 * (lp + g @ g) + Vp / L) / 26
        # kinetic at preimage? instead evaluate model as function of preimage coordinate: q -> M(flow(q))
        print(f'  {k:11s} stored {sc[k][row,ci,1]:.3f} arms(p) {out[k][0,1]:.3f} arms(preimage) {outx[k][0,1]:.3f} direct T+V(p) {Ep:.3f}')
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
