# SPDX-License-Identifier: Apache-2.0
"""JAX adapters for two frozen paths and an integer-amplitude restriction."""
from pathlib import Path
import shutil,json
def export(name):
    base=Path('geometry/steps18')
    dest=Path('evolve')/name
    dest.mkdir(exist_ok=True)
    src=(base/'state.py').read_text().replace('def build(instance):','def build_scaled(instance):')
    info=json.loads(Path('evolve',name.replace('Round','')+'.json').read_text())
    widths,steps,along=info['spec']
    assert len(widths)==1 and along and steps==[[1.5]]*len(steps)
    a=info['a'] if 'Round' not in name else [-7.,8.]
    src+=f"""
# Gaussian backflow and its path-dependent amplitude.
BETA,DEPTH,A0,A1={widths[0]},{len(steps)},{a[0]},{a[1]}
"""
    src+="""
def real_kernel(x):
    x=x.reshape(26,2)
    d=x[:,None,:]-x[None,:,:]
    r=(d-j.round(d))[...,None]+j.arange(-1,2)
    weight=j.exp(-4*j.pi**2*BETA*r*r)
    z=weight.sum(-1)
    U=2*j.pi/26*j.sum(z[...,0]*z[...,1])-13.
    g=-j.pi/(6*26)*((weight*r).sum(-1)*z[...,::-1]).sum(axis=1)
    return U,g.ravel()

def trajectory(x):
    def step(i,pair):
        z,amp=pair
        u,g=real_kernel(z)
        return z+1.5*g,amp-2*j.where(i==0,A0,A1/(DEPTH-1))*u
    return jax.lax.fori_loop(0,DEPTH,step,(x,j.zeros((),dtype=x.dtype)))

def real_push(x):
    return trajectory(x)[0]

@jax.custom_jvp
def real_pull(y):
    def backward(i,current):
        def active(t):
            return (t[0]<192)&(t[2]>2.e-15)
        def step(t):
            k,x,_=t
            z=current-1.5*real_kernel(x)[1]
            return k+1,z,j.max(j.abs(z-x))
        return jax.lax.while_loop(active,step,(0,current,j.array(1.,dtype=y.dtype)))[1]
    return jax.lax.fori_loop(0,DEPTH,backward,y)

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
        return sign,log+jax.vmap(lambda t:trajectory(t)[1])(y)
    return apply
"""
    (dest/'state.py').write_text(src)
    for b in [310052,685120]:
        shutil.copyfile(base/f'scaled_{b}.npz',dest/f'scaled_{b}.npz')
if __name__=='__main__':
    for k in ['path','deep','pathRound']:export(k)
