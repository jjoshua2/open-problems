import importlib.util, numpy as np, jax, time, sys
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
R='../heg-periodic-fields/'
def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o);return o
inst=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=30))
star=module(R+'shells/state3.py','s')
ps={k:v for k,v in np.load(R+'shells/star14_30.npz').items()}
fj=star.make(inst,jnp)
lp=jax.jit(jax.vmap(lambda z: fj(ps,z)[1]))
L=30*(14*np.pi*4/3)**(1/3.)
rng=np.random.default_rng(7)
C=8
for step in [float(s) for s in sys.argv[1:]]:
    x=rng.uniform(0,L,(C,42)); l=np.asarray(lp(jnp.asarray(x)))
    acc=0; n=0
    for it in range(150):
        prop=x+step*rng.normal(size=x.shape)
        l2=np.asarray(lp(jnp.asarray(prop)))
        a=np.log(rng.uniform(size=C))<2*(l2-l)
        x=np.where(a[:,None],prop,x); l=np.where(a,l2,l)
        if it>=50: acc+=a.sum(); n+=C
    print('step',step,'acc',acc/n,'logpsi',l.mean(),flush=True)
