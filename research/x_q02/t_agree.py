import importlib.util, numpy as np, jax, time
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
R='../heg-periodic-fields/'
def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o);return o
inst=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=30))
star=module(R+'shells/state3.py','s'); modes=module(R+'modes/state.py','m')
ps={k:v for k,v in np.load(R+'shells/star14_30.npz').items()}
pm={k:v for k,v in np.load(R+'modes/cycle-14_30.npz').items()}
L=30*(14*np.pi*4/3)**(1/3)
rng=np.random.default_rng(11); X=rng.uniform(0,L,(12,42))
for name,mod,p in (('star',star,ps),('pr52',modes,pm)):
    fn=mod.make(inst,np); fj=mod.make(inst,jnp)
    ref=np.array([fn(p,x) for x in X])
    jf=jax.jit(jax.vmap(lambda z: jnp.stack(fj(p,z))))
    out=np.asarray(jf(jnp.asarray(X)))
    print(name,'max |dlog|',np.abs(out[:,1]-ref[:,1]).max(),'sign mismatch',int((out[:,0]!=ref[:,0]).sum()), ref[:,1].mean())
