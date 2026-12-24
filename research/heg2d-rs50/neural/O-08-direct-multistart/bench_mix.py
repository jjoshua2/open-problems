import os, sys, time, json
try: open('/proc/self/oom_score_adj','w').write('1000')
except Exception: pass
import numpy as np
sys.path.insert(0,'/workspace/hubbard/verifier')
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
from qrec_verify import continuum as C, external as EX
import direct
inst=json.load(open('instance.json'))
st=EX.load_state('jax:state.py:build','scaled_310052.npz',inst)
L=451.8888386354951; n=26
lpb=jax.jit(lambda x: jnp.real(C.logpsi_fn(st.model, st.variables)(x)))
rng=np.random.default_rng(7)
for kind,c in [('compressed',0.25),('uniform',1.0)]:
    x0=direct.make_start(kind,16,n,L,rng,c)
    # all-electron, step 3
    x=x0.copy(); lp=np.asarray(lpb(jnp.asarray(x))); t=time.time()
    for it in range(1,401):
        y=np.mod(x+rng.normal(0,3.0,x.shape),L); ly=np.asarray(lpb(jnp.asarray(y)))
        ok=np.log(rng.uniform(size=len(x)))<2*(ly-lp); x=np.where(ok[:,None],y,x); lp=np.where(ok,ly,lp)
        if it in (25,50,100,200,400):
            d=direct.diagnostics(x,n,L); print(kind,'all-e moves',it,'lp %.2f'%lp.mean(),'rg %.4f'%d['rg'].mean(),'t %.0f'%(time.time()-t),flush=True)
