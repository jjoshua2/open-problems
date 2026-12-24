import os, sys
HERE = '/workspace/o47_marginal_start'
SD = HERE + '/research/heg2d-rs50/neural/HEG2D-size'
BB = HERE + '/research/heg2d-rs50/neural/'
os.chdir(SD)
sys.path[:0] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import adjust_state as AS
sys.path.insert(0, HERE)
L = np.sqrt(26 * np.pi) * 50
m = jax.jit(AS.model(False, 50, 'shape'))
def diag(x):
    r = (x % L).reshape(-1, 26, 2)
    z = np.exp(2j * np.pi * r / L).mean(1)
    ang = np.angle(z)
    d = r / L - ang[:, None, :] / (2 * np.pi); d -= np.round(d)
    rg = np.sqrt((d ** 2).sum(-1).mean(1))
    dd = r[:, :, None] - r[:, None]; dd -= L * np.round(dd / L); dist = np.sqrt((dd ** 2).sum(-1))
    dist[:, np.arange(26), np.arange(26)] = np.inf
    return rg, dist.min((1, 2)) / L, (dist < 0.15 * L).sum((1, 2)) / 26
for name in ['new50', 'newlong']:
    rows = np.load(f'adjust/{name}_eval.npz')['rows']
    xu = rows[..., 2:54].reshape(-1, 52)
    lp = np.concatenate([np.asarray(m(jnp.asarray(xu[i:i+64] * L))[1]) for i in range(0, len(xu), 64)])
    arms = np.load(f'adjust/{name}_arms.npz')['16_old'].reshape(-1, 2)
    sh = np.load(f'adjust/{name}_eval.npz')['shift'].ravel()
    lw_base_native = arms[:, 0] + 2 * sh
    # weight of shape relative to base? use archived pack? just report
    rg, md, nb = diag(xu * L)
    base_w = np.exp(lw_base_native - lw_base_native.max()); base_w /= base_w.sum()
    print(name, 'guide-sample mean log|psi_shape|', lp.mean().round(2), 'sd', lp.std().round(2), 'rg', rg.mean().round(4), 'mind', md.mean().round(4), 'nb015', nb.mean().round(3))
    print('   base-weighted (approx, base weights)', (base_w * lp).sum().round(2), 'ess', (1 / (len(base_w) * (base_w**2).sum())).round(3))
    # starts: chains alternate uniform/compressed; check nothing
