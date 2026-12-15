# SPDX-License-Identifier: Apache-2.0
"""JAX adapter on top of the frozen path-dependent Gaussian state."""
from eval_coupled import *
import shutil
def export(tag,kind='all'):
    info=config(tag)
    p=np.array(info['p'])
    n=info['n']
    assert bound(p)/n<.81 and np.all(p[6:]==0)
    a=np.array(info['pars'][kind]['a'])
    assert np.all(a[~restrict('charge')[:P]]==0)
    dest=here/(tag if kind=='all' else kind)
    dest.mkdir(exist_ok=True)
    src=(out/'split/state.py').read_text().replace('def build(instance):','def build_split(instance):')
    src+=f"""
# Last radial flow in fractional coordinates.
RADII={widths.tolist()}
MOTION={(p[:6]/n).tolist()}
STEPS={n}
PAIR={a[:6].tolist()}
ANGLES={a[M:][(I<6)&(J<6)].tolist()}
"""
    src+="""
def fields6(x):
    x=x.reshape(26,2)
    d=x[:,None,:]-x[None,:,:]
    r=(d-j.round(d))[...,None]+j.arange(-1,2)
    weight=j.exp(-4*j.pi**2*j.asarray(RADII)[:,None,None,None,None]*r[None]**2)
    z=weight.sum(-1)
    U=2*j.pi/26*j.sum(z[...,0]*z[...,1],axis=(1,2))-2*j.pi
    g=-j.pi/(6*26)*((weight*r[None]).sum(-1)*z[...,::-1]).sum(axis=2)
    return U,g.reshape(6,52)

def angular(x):
    U,g=fields6(x)
    gram=g@g.T
    return U@j.asarray(PAIR)+4096.*gram[np.triu_indices(6)]@j.asarray(ANGLES)

def drift(x):
    return j.asarray(MOTION)@fields6(x)[1]

def advance(x):
    return jax.lax.fori_loop(0,STEPS,lambda i,z:z+drift(z),x)

@jax.custom_jvp
def recover(y):
    def backward(i,current):
        def active(t):
            return (t[0]<224)&(t[2]>2.e-15)
        def step(t):
            k,x,_=t
            z=current-drift(x)
            return k+1,z,j.max(j.abs(z-x))
        return jax.lax.while_loop(active,step,(0,current,j.array(1.,dtype=y.dtype)))[1]
    return jax.lax.fori_loop(0,STEPS,backward,y)

@recover.defjvp
def recover_jvp(primals,tangents):
    y,=primals
    dy,=tangents
    x=recover(y)
    return x,j.linalg.solve(jax.jacfwd(advance)(x),dy)

def build(instance):
    base=build_split(instance)
    length=50*np.sqrt(26*np.pi)
    def apply(params,x):
        y=jax.vmap(recover)(x.reshape(-1,52)/length)
        sign,log=base(params,y*length)
        return sign,log+jax.vmap(angular)(y)
    return apply
"""
    if kind=='motion':
        c=info['pars'][kind]['weight']
        i,jj=np.triu_indices(6)
        np.testing.assert_allclose(a[M:][(I<6)&(J<6)],c*p[i]*p[jj]*np.where(i==jj,1.,2.),rtol=0,atol=1.e-12)
        src=src[:src.index('\nANGLES=')]+f'\nSQUARED={c}'+src[src.index('\n\ndef fields6'):]
        src=src.replace('    gram=g@g.T\n    return U@j.asarray(PAIR)+4096.*gram[np.triu_indices(6)]@j.asarray(ANGLES)',
                        '    D=STEPS*(j.asarray(MOTION)@g)\n    return U@j.asarray(PAIR)+4096.*SQUARED*(D@D)')
    (dest/'state.py').write_text(src)
    for b in [310052,685120]:
        f=f'scaled_{b}.npz'
        shutil.copyfile(out/'split'/f,dest/f)
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag in ['single','motion','rank','spectrum','weak']:export('compressed',tag)
        else:export(tag)
