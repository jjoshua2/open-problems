import os,sys,time,importlib.util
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
def gl(z):
    g=jax.grad(lp)(z)
    lap=jnp.trace(jax.jacfwd(jax.grad(lp))(z))
    return lp(z),g,lap
f=jax.jit(gl)
t=time.time(); a,g,l=f(x); l.block_until_ready(); print('compile',time.time()-t,float(a),float(l),flush=True)
t=time.time()
for i in range(5): f(x)[2].block_until_ready()
print('s/config',(time.time()-t)/5)
def gl2(z):
    a,gg=jax.value_and_grad(lp)(z)
    return a,gg
f2=jax.jit(gl2); t=time.time(); f2(x)[0].block_until_ready(); print('vg compile',time.time()-t)
t=time.time()
for i in range(5): f2(x)[0].block_until_ready()
print('vg s/config',(time.time()-t)/5)
