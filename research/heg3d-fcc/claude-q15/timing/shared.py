# python shared.py ENTRY_FOLDER SAMPLES.npz VERIFIER OUT.json : seconds of the shared research verifier for the same 16 recorded samples, chunk 4, 1 and 4 workers, both of its kinetic energies; one move of 128 chains. After timing/shared.py of X-heg-kernel-timing
import sys,time,json
d,s,V,out=sys.argv[1:5]; sys.path.insert(0,V)
import numpy as np,jax,jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
from qrec_verify import external as EX, continuum as C
from concurrent.futures import ThreadPoolExecutor
K=4; inst=json.load(open(d+'/instance.json')); st=EX.load_state('jax:'+d+'/state.py:build',d+'/params.npz',inst); m,v=st.model,st.variables
cell=C.cell_from_instance(inst); ew=C.Ewald.build(cell.A); q=jnp.asarray(np.load(s)['x'][:16]); r={}
la=jax.jit(lambda q: jnp.real(C.logpsi_fn(m,v)(q))); z=jnp.tile(q,(8,1)); la(z).block_until_ready()
t=time.time(); [la(z).block_until_ready() for _ in range(5)]; r['move']=(time.time()-t)/5; print('move',r['move'],flush=True)
for me in ('revrev','fdpsi'):
    f=jax.jit(C.local_energy_parts_fn(m,v,cell,ew,me)); jax.device_get(f(q[:K]))
    for W in (4,1):
        t=time.time()
        with ThreadPoolExecutor(W) as p: o=list(p.map(lambda i: jax.device_get(f(q[i:i+K])),range(0,16,K)))
        r[f'{me}_{W}']=(time.time()-t)/16; r[me+'_e']=np.concatenate([np.real(a[0]) for a in o]).tolist(); print(me,W,r[f'{me}_{W}'],flush=True); json.dump(r,open(out,'w'))
