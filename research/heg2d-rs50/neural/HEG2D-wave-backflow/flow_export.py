# SPDX-License-Identifier: Apache-2.0
"""Make a standalone JAX adapter by extending the prior all-triads state."""
from flow_fit import *
out=folder/'states'
out.mkdir(exist_ok=True)
src=Path('states/state.py').read_text().replace('def build(instance):','def build_triads(instance):')
src+='\n# Additional displacement uses charge only. Orbit averages are encoded exactly.\n'
src+='FLOW_Q = '+repr(np.rint(K/(2*np.pi)).astype(int).tolist())+'\n'
src+='FLOW_ABC = '+repr(abc.tolist())+'\n'
src+='FLOW_IDS = '+repr(np.repeat(np.arange(12),sizes).tolist())+'\n'
src+='FLOW_FACTORS = '+repr(np.repeat(1./(scale*sizes),sizes).tolist())+'\n'
src+="""
def flow_field(x,p):
    k=2*j.pi*j.asarray(FLOW_Q)
    phase=x.reshape(26,2)@k.T
    co,si=j.cos(phase)/j.sqrt(26.),j.sin(phase)/j.sqrt(26.)
    c,s=co.sum(0),si.sum(0)
    scale=j.asarray(FLOW_FACTORS)*p[j.asarray(FLOW_IDS)]
    a,b,d=j.asarray(FLOW_ABC)
    r=j.zeros_like(c)
    t=j.zeros_like(c)
    for i,h,l in [(a,b,d),(b,d,a),(d,a,b)]:
        r=r.at[i].add(scale*(c[h]*c[l]-s[h]*s[l]))
        t=t.at[i].add(scale*(c[h]*s[l]+s[h]*c[l]))
    return -((si*r+co*t)@k).reshape(52)

def push(x,p):
    return jax.lax.fori_loop(0,12,lambda i,z:z+flow_field(z,p/12.),x)

@jax.custom_jvp
def pull(y,p):
    def backward(i,current):
        def step(carry):
            t,z,_=carry
            value=current-flow_field(z,p/12.)
            return t+1,value,j.max(j.abs(value-z))
        def active(carry):
            return (carry[0]<48)&(carry[2]>2.e-15)
        return jax.lax.while_loop(active,step,(0,current,j.array(1.,dtype=y.dtype)))[1]
    return jax.lax.fori_loop(0,12,backward,y)

@pull.defjvp
def pull_jvp(primals,tangents):
    y,p=primals
    dy,dp=tangents
    x=pull(y,p)
    A=jax.jacfwd(push)(x,p)
    _,velocity=jax.jvp(lambda q:push(x,q),(p,),(dp,))
    return x,j.linalg.solve(A,dy-velocity)

def build(instance):
    base=build_triads(instance)
    length=50*np.sqrt(26*np.pi)
    def apply(params,x):
        def inverse(y):
            return length*pull(y.reshape(52)/length,params['triad_flow'])
        return base(params,jax.vmap(inverse)(x))
    return apply
"""
(out/'state.py').write_text(src)
for tag,p in dict(np.load(folder/'frozen.npz')).items():
    assert abs(p).sum()/12<.48
    for b in (310052,685120):
        z=dict(np.load(f'states/all_{b}.npz'))
        np.savez(out/f'{tag}_{b}.npz',**z,triad_flow=p)
