import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c, jax, jax.numpy as jnp
C=c.Cell(125.)
z=np.load('vmc/start_A90.npz'); X=z['x']
P=c.unflatten(c.flatten(dict(np.load('starts/A90.npz'))))
f=lambda P,q: c.logpsi_one(C,P,q)[0]
g=jax.jit(jax.grad(f,1))
loc=c.make_local(C)
def parts(x):
    E,lp=loc(P,jnp.asarray(x)); V=float(C.vfun(jnp.asarray(x))); return float(E)*1e6/64, V*1e6/64, (float(E)-V)*1e6/64
rng=np.random.default_rng(3)
fresh=(C.sites[None]+0.25*125*rng.normal(size=(6,64,3))).reshape(6,192)
locb=jax.jit(jax.vmap(loc,(None,0)))
Es=np.asarray(locb(P,jnp.asarray(X))[0])*1e6/64
order=np.argsort(Es)
for i in list(order[:3])+list(order[-3:]):
    print('sampled', i, np.round(parts(X[i]),1))
for i in range(6): print('fresh', i, np.round(parts(fresh[i]),1))
print('sites', np.round(parts(C.sites.reshape(192)),1))
