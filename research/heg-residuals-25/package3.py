"""Export the fixed three-channel 3D hypothesis with identical packaged weights."""
from pathlib import Path
import hashlib
import json
import numpy as np
from closure3 import ks, names
base = Path("51/state.py").read_bytes()
assert hashlib.sha256(base).hexdigest()=="2c1fcb182196e1e482e865620157895e7946731906a55af6ded4f195f2540ca1"
spec = json.loads(Path("closure3-frozen.json").read_text())
source = base.decode().replace("def build(instance):","def base_build(instance):")
source += f"""

# Research hypothesis. Keep the original determinant and weights frozen.
def correction(x):
    import jax.numpy as jnp
    k0 = 2*np.pi/(40*(14*4*np.pi/3)**(1/3))
    r = x.reshape(-1,14,3)
    t = -({spec['center']})
    triangles = {[ks[h].tolist() for h in names]}
    a = {spec['coefficients']}
    spins = jnp.where(jnp.arange(14)<7,1.,-1.)
    for i,tris in enumerate(triangles):
        k = np.array(tris).reshape(-1,3)*k0
        q = r @ jnp.asarray(k.T)
        c = jnp.cos(q).reshape(len(x),14,-1,3)
        s = jnp.sin(q).reshape(len(x),14,-1,3)
        if i == 2:
            w = jnp.stack([jnp.ones(14),spins,spins],axis=1)[None,:,None,:]
            c,s = w*c,w*s
        u,v = c.sum(1),s.sum(1)
        prod = ((u[:,:,0]*u[:,:,1]-v[:,:,0]*v[:,:,1])*u[:,:,2]
                -(u[:,:,0]*v[:,:,1]+v[:,:,0]*u[:,:,1])*v[:,:,2])
        distinct = prod-jnp.sum(u*u+v*v,axis=2)+28.
        t = t+a[i]*jnp.mean(distinct,axis=1)/14**1.5
    return jnp.tanh(t)


def build(instance):
    if instance['instance_id'] != 'HEG3D/sc_14_P_7_7_40':
        raise ValueError('requires the 14-electron cubic cell at rs 40')
    original = base_build(instance)
    def apply(params,x):
        sign,logabs = original(params,x)
        return sign,logabs+correction(x)
    return apply
"""
Path("candidate3.py").write_text(source)
print("candidate3.py",hashlib.sha256(source.encode()).hexdigest())
