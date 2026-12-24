import os,sys,time,importlib.util,resource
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
x=jnp.asarray(rng.uniform(0,30*L,(42,)))
fj=st.make(inst,jnp)
def lp(z): return fj(p,z)[1]
f2=jax.jit(jax.value_and_grad(lp)); t=time.time(); a,g=f2(x); a.block_until_ready(); print('vg compile',time.time()-t,flush=True)
print('maxrss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,flush=True)
t=time.time()
for i in range(5): f2(x)[0].block_until_ready()
print('vg s/config',(time.time()-t)/5,flush=True)
# FD laplacian of log|psi| in bohr
h=1e-4
E=np.eye(42)*h
xs=np.concatenate([np.asarray(x)+E,np.asarray(x)-E])
fv=jax.jit(jax.vmap(lp))
t=time.time(); vals=np.asarray(fv(jnp.asarray(xs))); print('vmap compile',time.time()-t,flush=True)
lap=(vals[:42]+vals[42:]-2*float(a)).sum()/h**2
print('lap',lap,'maxrss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,flush=True)
t=time.time()
for i in range(3): np.asarray(fv(jnp.asarray(xs)))
print('vmap 84 s',(time.time()-t)/3)
