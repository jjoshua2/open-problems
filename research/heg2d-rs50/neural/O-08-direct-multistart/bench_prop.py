import os, sys, time, json
try: open('/proc/self/oom_score_adj','w').write('1000')
except Exception: pass
import numpy as np
sys.path.insert(0,'/workspace/hubbard/verifier')
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
from qrec_verify import continuum as C, external as EX
inst=json.load(open('instance.json'))
st=EX.load_state('jax:state.py:build','scaled_310052.npz',inst)
L=451.8888386354951; n=26
lpb=jax.jit(lambda x: jnp.real(C.logpsi_fn(st.model, st.variables)(x)))
z=np.load('equil_uniform.npz'); x=z['x']; lp=z['lp']
B=len(x)
rng=np.random.default_rng(5)
t=time.time(); lpb(jnp.asarray(x)).block_until_ready(); print('compile+run',time.time()-t,flush=True)
t=time.time()
for i in range(5): lpb(jnp.asarray(x)).block_until_ready()
print('per eval B=16',(time.time()-t)/5,flush=True)
for step in [3.,6.,10.,15.,20.,30.]:
    xx=x.copy(); ll=lp.copy(); acc=[]; disp=[]
    for it in range(30):
        y=np.mod(xx+rng.normal(0,step,xx.shape),L); ly=np.asarray(lpb(jnp.asarray(y)))
        ok=np.log(rng.uniform(size=B))<2*(ly-ll); xx=np.where(ok[:,None],y,xx); ll=np.where(ok,ly,ll); acc.append(ok.mean())
    d=xx-x; d-=L*np.round(d/L)
    print('all step',step,'acc',round(float(np.mean(acc)),3),'rms disp per coord',round(float(np.sqrt((d**2).mean())),2),flush=True)
