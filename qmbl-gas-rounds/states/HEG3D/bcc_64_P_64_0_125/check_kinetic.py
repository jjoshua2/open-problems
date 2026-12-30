import sys; sys.path.insert(0,'../../../train')
import jax; jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
from train import *
import state
s,inst,p=load('./ramped.npz'); p=complete(p)
z=np.load('./fresh1.npz')
x=np.concatenate([z['x'][:3],z['o'][:3]])
E=Engine(inst,p,'double'); e,l,sg,l2,g2=E.energy(p,x)
ap=state.build(inst); q={k:jnp.asarray(v) for k,v in p.items()}
f=lambda y: ap(q,y[None])[1][0]
g=jax.grad(f)
@jax.jit
def lap(y):
    I=jnp.eye(y.size)
    G,lin=jax.linearize(g,y)
    return G@G, jax.lax.map(lambda v: v@lin(v),I).sum()
for i in range(len(x)):
    a,b=lap(jnp.asarray(x[i])); rs2=float(inst['params']['rs'])**2
    print(i,float(a),g2[i],float(b),l2[i],'kinetic uHa/e jax',-.5e6*(float(a)+float(b))/64,'engine',-.5e6*(g2[i]+l2[i])/64, 'ratio',float(a)/g2[i],flush=True)
