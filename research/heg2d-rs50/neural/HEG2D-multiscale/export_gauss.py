# SPDX-License-Identifier: Apache-2.0
"""Add a fixed real-space correction directly to each original scaled checkpoint."""
from pathlib import Path
import shutil
def export():
    base=Path('geometry/steps18')
    dest=Path('response2/real')
    dest.mkdir(exist_ok=True)
    src=(base/'state.py').read_text().replace('def build(instance):','def build_scaled(instance):')
    src+="""
# Fixed periodic charge correction. No new arrays or basis tables.
def real_kernel(x):
    x=x.reshape(26,2)
    d=x[:,None,:]-x[None,:,:]
    r=(d-j.round(d))[...,None]+j.arange(-1,2)
    weight=j.exp(-4*j.pi**2*r*r)
    z=weight.sum(-1)
    U=2*j.pi/26*j.sum(z[...,0]*z[...,1])-13.
    g=-j.pi/(6*26)*((weight*r).sum(-1)*z[...,::-1]).sum(axis=1)
    return U,g.ravel()

def real_push(x):
    return jax.lax.fori_loop(0,3,lambda i,z:z+real_kernel(z)[1],x)

@jax.custom_jvp
def real_pull(y):
    def backward(i,current):
        def active(t):
            return (t[0]<96)&(t[2]>2.e-15)
        def step(t):
            k,x,_=t
            z=current-real_kernel(x)[1]
            return k+1,z,j.max(j.abs(z-x))
        return jax.lax.while_loop(active,step,(0,current,j.array(1.,dtype=y.dtype)))[1]
    return jax.lax.fori_loop(0,3,backward,y)

@real_pull.defjvp
def real_jvp(primals,tangents):
    y,=primals
    dy,=tangents
    x=real_pull(y)
    return x,j.linalg.solve(jax.jacfwd(real_push)(x),dy)

def build(instance):
    base=build_scaled(instance)
    length=50*np.sqrt(26*np.pi)
    def apply(params,x):
        y=jax.vmap(real_pull)(x.reshape(-1,52)/length)
        sign,log=base(params,y*length)
        return sign,log-2*jax.vmap(lambda t:real_kernel(t)[0])(y)
    return apply
"""
    (dest/'state.py').write_text(src)
    for b in [310052,685120]:
        shutil.copyfile(base/f'scaled_{b}.npz',dest/f'scaled_{b}.npz')
if __name__=='__main__':export()
