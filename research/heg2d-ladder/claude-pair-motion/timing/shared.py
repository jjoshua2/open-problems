# same 16 recorded samples of 114 electrons, rs 30 (8 per full run), chunk 4: shared verifier with 1 and 4 workers, both of its Laplacians; moves of 128 chains
import sys,time,json
sys.path.insert(0,'VERIFIER_CHECKOUT')
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
from qrec_verify import external as EX, continuum as C
from concurrent.futures import ThreadPoolExecutor
d='../square_114_P_57_57_30'; K=4
inst=json.load(open(d+'/instance.json')); st=EX.load_state('jax:'+d+'/state.py:build',d+'/params.npz',inst); m,v=st.model,st.variables
cell=C.cell_from_instance(inst); ew=C.Ewald.build(cell.A); q=jnp.asarray(np.load('../square_114_P_57_57_30/checks/compare-evaluators.npz')['x'][:16]); r={}
la=jax.jit(lambda q: jnp.real(C.logpsi_fn(m,v)(q))); z=jnp.tile(q,(8,1)); la(z).block_until_ready()
t=time.time(); [la(z).block_until_ready() for _ in range(5)]; r['move']=(time.time()-t)/5
for me in ('revrev','fdpsi'):
    f=jax.jit(C.local_energy_parts_fn(m,v,cell,ew,me)); jax.device_get(f(q[:K]))
    for W in (1,4):
        t=time.time()
        with ThreadPoolExecutor(W) as p: o=list(p.map(lambda i: jax.device_get(f(q[i:i+K])),range(0,16,K)))
        r[f'{me}_{W}']=(time.time()-t)/16; r[me+'_e']=np.concatenate([a[0].real for a in o]).tolist(); print(me,W,r[f'{me}_{W}'],flush=True)
json.dump(r,open('shared.json','w')); print('move',r['move'])
