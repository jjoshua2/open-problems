import os,sys,time,importlib.util
os.environ.setdefault('JAX_PLATFORMS','cpu')
import numpy as np
R='/workspace/x_q02_3d14_rs30/research/heg-periodic-fields/'
def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o);return o
import jax; jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
inst=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=30))
st=module(R+'shells/state3.py','st3')
p={k:v for k,v in np.load(R+'shells/star14_30.npz').items()}
rng=np.random.default_rng(1); L=(14*np.pi*4/3)**(1/3)
x=rng.uniform(0,30*L,(4,42))
f=st.make(inst,np)
t=time.time(); ref=[f(p,xx) for xx in x]; print('numpy s/config',(time.time()-t)/4,ref,flush=True)
fj=st.make(inst,jnp)
jf=jax.jit(lambda z: fj(p,z)[1])
t=time.time(); v=jf(jnp.asarray(x[0])); v.block_until_ready(); print('jax compile',time.time()-t,float(v),flush=True)
t=time.time()
for i in range(20): jf(jnp.asarray(x[0])).block_until_ready()
print('jax s/config',(time.time()-t)/20)
