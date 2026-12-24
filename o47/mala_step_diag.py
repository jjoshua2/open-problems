"""Diagnose corrected-MALA behaviour from the compressed start: acceptance and escape vs step size."""
import os, sys, numpy as np
HERE = '/workspace/o47_marginal_start'
SD = HERE + '/research/heg2d-rs50/neural/HEG2D-size'
BB = HERE + '/research/heg2d-rs50/neural/'
os.chdir(SD)
sys.path[:0] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
import adjust_state as AS
L = np.sqrt(26 * np.pi) * 50
m = AS.model(False, 50, 'shape')
lpb = jax.jit(lambda x: m(x % L)[1])
gradb = jax.jit(jax.vmap(jax.grad(lambda z: m(z[None] % L)[1][0])))
st = np.load(HERE + '/runs/malafix_compressed/sampler_state.npz', allow_pickle=True)
x0 = st['x']; lp0 = st['lp']
print('current logpsi', np.round(lp0, 0))
g = np.asarray(gradb(jnp.asarray(x0)))
print('grad norm per chain', np.round(np.linalg.norm(g, axis=1), 2), ' max |g|', np.round(np.abs(g).max(1), 2))
rng = np.random.default_rng(1)
def mala(x, lp, h, nsteps):
    acc = 0
    for t in range(nsteps):
        gg = 2.0 * np.asarray(gradb(jnp.asarray(x)))
        y = (x + 0.5 * h * h * gg + h * rng.normal(size=x.shape)) % L
        ly = np.asarray(lpb(jnp.asarray(y)))
        gy = 2.0 * np.asarray(gradb(jnp.asarray(y)))
        dx = (x - y + 0.5 * L) % L - 0.5 * L
        fwd = dx + 0.5 * h * h * gg
        bwd = -dx + 0.5 * h * h * gy
        lq = -(bwd ** 2).sum(1) / (2 * h * h) + (fwd ** 2).sum(1) / (2 * h * h)
        ok = np.log(rng.uniform(size=len(x))) < 2 * (ly - lp) + lq
        ok &= np.isfinite(ly)
        x = np.where(ok[:, None], y, x); lp = np.where(ok, ly, lp); acc += ok.mean()
    return x, lp, acc / nsteps
for h in [3.6, 1.8, 0.9, 0.45, 0.2]:
    x, lp, a = mala(x0.copy(), lp0.copy(), h, 40)
    print(f'h={h}: acc {a:.3f} logpsi after 40 steps per chain', np.round(lp, 0))
