import os, sys, numpy as np
sys.path.insert(0, '.')
import bcc27 as b, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree
rs=float(sys.argv[1]); f=sys.argv[2]
C=b.Cell(rs); P0=b.init(C)
flat0, unravel = ravel_pytree({k: jnp.asarray(v,float) for k,v in P0.items()})
z=np.load(f); it=z['iterates']
LP=jax.jit(jax.vmap(lambda th,x: b.logpsi(C, unravel(th), x.reshape(b.N,3)).real,(None,0)))
loc=b.make_local(C)
E_b=jax.jit(jax.vmap(lambda th,x: loc(unravel(th),x)[0].real,(None,0)))
key=jax.random.key(3); x=(jax.random.uniform(key,(256,b.N,3))@jnp.asarray(C.A)).reshape(256,81)
# burn with last iterate
th=jnp.asarray(it[-1])
for s in range(40):
    for j in range(b.N):
        key,k1,k2=jax.random.split(key,3)
        prop=x.reshape(-1,b.N,3).at[:,j].add(0.1*C.L*jax.random.normal(k1,(len(x),3)))
        fr=prop@jnp.asarray(C.Ainv); prop=((fr-jnp.floor(fr))@jnp.asarray(C.A)).reshape(-1,81)
        l2=LP(th,prop); u=jnp.log(jax.random.uniform(k2,(len(x),)))<2*(l2-LP(th,x)); x=jnp.where(u[:,None],prop,x)
for i in range(len(it)-1):
    l1=np.asarray(LP(jnp.asarray(it[i]),x)); l2=np.asarray(LP(jnp.asarray(it[i+1]),x))
    E=np.asarray(E_b(jnp.asarray(it[i]),x))
    print(i, i+1, 'std dlogpsi %.4f'%np.std(l2-l1), 'max|dlogpsi| %.3f'%np.abs(l2-l1-np.mean(l2-l1)).max(), 'E %.1f +- %.1f'%(E.mean(), E.std()/16))
