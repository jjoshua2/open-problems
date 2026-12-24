import os, sys, time, json, resource
try: open('/proc/self/oom_score_adj','w').write('1000')
except Exception: pass
import numpy as np
sys.path.insert(0,'/workspace/hubbard/verifier')
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
from qrec_verify import continuum as C, external as EX
inst=json.load(open('instance.json'))
st=EX.load_state('jax:state.py:build','scaled_310052.npz',inst)
cell=C.cell_from_instance(inst); n=cell.n
ew=C.Ewald.build(cell.A)
el=jax.jit(C.local_energy_parts_fn(st.model, st.variables, cell, ew, 'hessian'))
X=np.concatenate([np.load(f'pilot_{k}/block_002.npz')['x'][-1] for k in ('uniform','crystal','compressed')])
print('configs',X.shape,flush=True)
t=time.time(); r=el(jnp.asarray(X[:4])); jax.block_until_ready(r); print('compile',time.time()-t,flush=True)
E=[]
for B in [4,8,16]:
    t=time.time(); r=el(jnp.asarray(X[:B])); jax.block_until_ready(r); dt=time.time()-t
    e=np.real(np.asarray(r[0]))
    print('B',B,'run %.1f'%dt,'per %.2f'%(dt/B),'E uHa/e',np.round(e*1e6/n,1),'rss %.2f'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
