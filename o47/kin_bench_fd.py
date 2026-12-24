import os, sys, time, resource
try: open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception: pass
HERE = '/workspace/o47_marginal_start'
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[1:1] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import adjust_state as AS
L = np.sqrt(26 * np.pi) * 50
m = AS.model(False, 50, 'shape')
fwd = jax.jit(lambda X: m(X))
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
X = z['x'][0, :2] % L
# reference from kinetic run: not available; compute jvp laplacian for first config
def logf(q): return m(q[None])[1][0]
g1 = jax.grad(logf)
def obs(q):
    g = g1(q)
    def body(i, acc):
        e = jnp.zeros(52).at[i].set(1.)
        _, hv = jax.jvp(g1, (q,), (e,))
        return acc + hv[i]
    return logf(q), jax.lax.fori_loop(0, 52, body, 0.), g @ g
obsj = jax.jit(obs)
t=time.time(); lg, lap, gg = obsj(jnp.asarray(X[0])); lg.block_until_ready(); print('jvp compile+run', time.time()-t, flush=True)
t=time.time(); lg, lap, gg = obsj(jnp.asarray(X[1])); lg.block_until_ready(); print('jvp run', time.time()-t, float(lap), float(gg), flush=True)
I = np.eye(52)
def fd(x, h):
    Y = np.vstack([x + h*I, x - h*I, x[None]])
    t=time.time(); s, l = fwd(jnp.asarray(Y)); l = np.asarray(l); 
    lp = (l[:52] + l[52:104] - 2*l[104]).sum() / h**2
    return lp, time.time()-t, l
t=time.time(); fwd(jnp.asarray(X)); print('fwd compile', time.time()-t, flush=True)
for h in [1e-3, 3e-3, 1e-2, 3e-2]:
    for c in range(2):
        lp, dt, l = fd(X[c], h)
        lg, lap, gg = obsj(jnp.asarray(X[c]))
        print('h', h, 'cfg', c, 'fd lap', lp, 'jvp lap', float(lap), 'diff', lp-float(lap), 'dt', dt, flush=True)
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
