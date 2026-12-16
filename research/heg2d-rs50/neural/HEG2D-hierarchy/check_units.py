# SPDX-License-Identifier: Apache-2.0
"""Independently recover the saved local energy using a Cartesian JAX Hessian."""
import json
from pathlib import Path
import numpy as np
from generate import dims,energy
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from state_capped import build

def check(label):
    n,rs,L=dims(label)
    model=build(json.loads(Path('instances',label+'.json').read_text()))
    p=dict(np.load(f'models/{label}/params.npz'))
    pts=np.load(f'archive/{label}.npz')['point']
    x=pts[:,2:2+2*n].copy()
    def log(z):return model(p,z[None])[1][0]
    def kinetic(z):
        g=jax.grad(log)(z)
        return -.5*(j.trace(jax.hessian(log)(z))+g@g)/n
    k=np.array(jax.jit(jax.vmap(kinetic))(x*L))
    v=energy(x.reshape(len(x),n,2),L)
    # Restore the constant background, real self and reciprocal self omitted by energy differences.
    from scipy.special import erfc
    norm=np.linalg.norm([(i,k) for i in range(-7,8) for k in range(-7,8) if i>0 or (i==0 and k>0)],axis=1)
    q=norm[norm<3.]
    v+=(np.sum(erfc(3.5*q)/q)-3.5/np.sqrt(np.pi)-n*np.sqrt(np.pi)/3.5+np.sum(erfc(np.pi*norm/3.5)/norm))/L
    err=np.max(abs(1.e6*(k+v)-pts[:,0]))
    print(label,err,flush=True)
    np.testing.assert_allclose(v,pts[:,1],atol=1.e-11,rtol=0.)
    assert err<1.e-5
    jax.clear_caches()
if __name__=='__main__':
    for s in ('21_P_21_0_10','26_P_13_13_10'):check(s)
