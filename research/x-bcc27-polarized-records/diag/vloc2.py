import os, sys, json, numpy as np
os.environ['QMBL_ISOLATE'] = '0'
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
sys.path.insert(0, '/workspace/x_bcc27_pol')
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from qrec_verify import external as ex, continuum as cn
import bcc27 as b
inst = json.load(open('/workspace/x_bcc27_pol/packaged/inst.json'))
ls_ = ex.load_state('jax:state.py:build', 'bcc27_rs30_it14.npz', inst); model, variables = ls_.model, ls_.variables
cell = cn.make_cell(3, 'bcc', 27, 0, 30.); ew = cn.Ewald.build(cell.A)
s = np.load('/workspace/x_bcc27_pol/diag/it14_samples.npz'); X = s['X'][:64]; E = s['E'][:64]
f = jax.jit(cn.local_energy_parts_fn(model, variables, cell, ew, 'revrev'))
Ev, tl, tg = f(jnp.asarray(X))
C = b.Cell(30.); z = np.load('bcc27_rs30_it14.npz'); P = {k: jnp.asarray(z[k], float) for k in z.files if k != 'rs'}
loc = jax.jit(b.make_local(C))
Eo = np.array([float(loc(P, jnp.asarray(x / 30.))[0].real) for x in X])
Vo = np.array([1e6 / 27 * float(C.vfun(jnp.asarray(x))) for x in X])
Vv = np.asarray(jax.vmap(ew.energy_fn(27))(jnp.asarray(X))) * 1e6 / 27
print('V ours - V verifier (uHa/e): mean %.3f max %.3f' % ((Vo - Vv).mean(), np.abs(Vo - Vv).max()))
To = Eo - Vo
Tv = np.asarray(tl).real * 1e6 / 27
print('T ours mean %.2f  T verifier revrev mean %.2f  ratio %.5f' % (To.mean(), Tv.mean(), (Tv / To).mean()))
print('per config ratio Tv/To', np.round(Tv / To, 4)[:12])
print('T_grad verifier mean uHa/e', (np.asarray(tg) * 1e6 / 27).mean())
