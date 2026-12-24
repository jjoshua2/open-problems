import os, sys, json, numpy as np
os.environ['QMBL_ISOLATE'] = '0'
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
from qrec_verify import external as ex, continuum as cn
inst = json.load(open('/workspace/x_bcc27_pol/packaged/inst.json'))
ls_ = ex.load_state('jax:state.py:build', 'bcc27_rs30_it14.npz', inst); model, variables = ls_.model, ls_.variables
cell = cn.make_cell(3, 'bcc', 27, 0, 30.)
ew = cn.Ewald.build(cell.A)
s = np.load(sys.argv[1]); X = s['X']; E = s['E']
res = {}
for m in ['revrev', 'fdpsi']:
    f = jax.jit(cn.local_energy_parts_fn(model, variables, cell, ew, m))
    out = [np.asarray(f(jnp.asarray(X[i:i+32]))[0]) for i in range(0, len(X), 32)]
    Ev = np.concatenate(out).real * 1e6 / 27
    res[m] = Ev
    d = Ev - E
    print(m, 'verifier mean %.1f  our mean %.1f  diff mean %.2f  max|diff| %.3g  median diff %.3f' % (Ev.mean(), E.mean(), d.mean(), np.abs(d).max(), np.median(d)))
np.savez('../diag/vloc_it14.npz', E_ours=E, **{'E_'+k: v for k, v in res.items()})
