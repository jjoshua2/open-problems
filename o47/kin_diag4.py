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
import cell_bank as cb
L = np.sqrt(26 * np.pi) * 50
S = SA.Scorer()
z = np.load(os.path.join(HERE, 'runs/all_uniform/block_060.npz'))
sc = np.load(os.path.join(HERE, 'runs/all_uniform/scores_s2.npz'))
m = AS.model(False, 50, 'base')
gb = jax.jit(jax.grad(lambda zz: m(zz[None])[1][0]))
for (bi, ri, ci) in [(60, 0, 0), (60, 4, 5)]:
    x = z['x'][ri, ci] % L
    xu = (x / L)[None]
    s, lg, E, Gn = S.native(xu)
    V = np.array([__import__('cell_eval').ewald(xu.reshape(1, 26, 2), False)[0]])
    rows = np.column_stack([E, V, xu, Gn])
    xx, u = cb.positions(rows, 26)
    print('positions equal xu?', np.abs(xx.reshape(1,52) - xu).max(), 'u vs native grad', np.abs(u - Gn).max())
    out, nat = S.arms(xu)
    row = bi * 5 + ri // 2
    print('base scored direct', out['base'][0, 1], 'stored', sc['base'][row, ci, 1])
    # gradient of base model in unit coords vs jet gradient
    g_ad = np.asarray(gb(jnp.asarray(x))) * L
    f, l, h, w = af.block(xx, u, False, 50)
    b, c = S.D['base']
    uu = f @ b - c
    vv, gg = af.cap(uu) if hasattr(af, 'cap') else (None, None)
    import adjust_plan as ap
    vv, gg = ap.cap(uu)
    y, J, ld = af.flow(xx, False)
    v16 = None
    # jet gradient of base: reconstruct as in adjust_state.verify
    F, Gj, Jj, ldj = af.jet(xx, False, 50)
    import residual_readout as rd
    v = rd.arm(16, 50)
    grad = u + Gj[:, :, 64:74] @ v + gg[:, None] * (Gj @ b)
    expect = np.linalg.solve(Jj.transpose(0, 2, 1), grad[:, :, None])[:, :, 0]
    print('  grad autodiff vs jet base: max diff', np.abs(g_ad - expect).max(), ' norm', np.abs(g_ad).max())
    # log check
    print('  log base model', float(m(jnp.asarray(x)[None])[1][0]))
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
