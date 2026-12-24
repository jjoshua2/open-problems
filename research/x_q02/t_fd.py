import os,sys,time,importlib.util,resource
import numpy as np
R='/workspace/x_q02_3d14_rs30/research/heg-periodic-fields/'
def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o);return o
import jax; jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
inst=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=30))
st=module(R+'shells/state3.py','st3')
P={k:v for k,v in np.load(R+'shells/star14_30.npz').items()}
fj=st.make(inst,jnp)
lp=lambda z: fj(P,z)[1]
vg=jax.jit(jax.value_and_grad(lp))
fv=jax.jit(jax.vmap(lp))
L=(14*np.pi*4/3)**(1/3); Lb=30*L
rng=np.random.default_rng(5)
for c in range(3):
    x=rng.uniform(0,Lb,42)
    a,g=vg(jnp.asarray(x)); a=float(a); g=np.asarray(g)
    res=[]
    for h in (1e-3,3e-4,1e-4,3e-5):
        E=np.eye(42)*h
        xs=np.concatenate([x+E,x-E])
        t=time.time(); vals=np.asarray(fv(jnp.asarray(xs)))
        lap=(vals[:42]+vals[42:]-2*a).sum()/h**2
        # gradient FD check
        gfd=(vals[:42]-vals[42:])/(2*h)
        res.append((h,lap,np.abs(gfd-g).max()))
    print(c,a,res,flush=True)
print('maxrss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
