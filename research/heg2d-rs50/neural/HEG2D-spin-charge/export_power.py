# SPDX-License-Identifier: Apache-2.0
"""Build a single-step charge-power extension to the scaled 18-step adapter."""
from fit_power import *
def export():
    base=__import__('pathlib').Path('geometry/steps18')
    dest=root/'states'
    dest.mkdir(exist_ok=True)
    script=(base/'state.py').read_text().replace('def build(instance):','def build_scaled(instance):')
    assert 'def build_scaled(instance):' in script
    table=dict(POWER_K=np.rint(K[abc[0]]/(2*np.pi)).astype(int),
               POWER_IDX=np.repeat(np.arange(len(idx)),sizes),
               POWER_WEIGHT=np.repeat(1./sizes,sizes))
    for key,val in table.items():script+=f'\n{key} = {val.tolist()}\n'
    script+="""
def power_terms(x):
    k=2*j.pi*j.asarray(POWER_K)
    phase=x.reshape(26,2)@k.T
    co,si=j.cos(phase),j.sin(phase)
    return co,si,co.mean(0),si.mean(0),k

def power_push(x,p):
    co,si,c,s,k=power_terms(x)
    weight=j.asarray(POWER_WEIGHT)*p[j.asarray(POWER_IDX)]/j.sum(k*k,axis=1)
    return x+2*(((co*s-si*c)*weight)@k).reshape(52)

def power_amp(x,a):
    _,_,c,s,_=power_terms(x)
    return 26*j.dot((c*c+s*s)*j.asarray(POWER_WEIGHT),a[j.asarray(POWER_IDX)])

@jax.custom_jvp
def power_pull(y,p):
    def active(t):
        return (t[0]<48)&(t[2]>2.e-15)
    def step(t):
        i,x,_=t
        z=y-(power_push(x,p)-x)
        return i+1,z,j.max(j.abs(z-x))
    return jax.lax.while_loop(active,step,(0,y,j.array(1.,dtype=y.dtype)))[1]

@power_pull.defjvp
def power_jvp(primals,tangents):
    y,p=primals
    dy,dp=tangents
    x=power_pull(y,p)
    A=jax.jacfwd(power_push)(x,p)
    _,velocity=jax.jvp(lambda q:power_push(x,q),(p,),(dp,))
    return x,j.linalg.solve(A,dy-velocity)

def build(instance):
    base=build_scaled(instance)
    length=50*np.sqrt(26*np.pi)
    def apply(params,x):
        y=jax.vmap(lambda t:power_pull(t.reshape(52)/length,params['power_flow']))(x)
        sign,log=base(params,y*length)
        return sign,log+jax.vmap(lambda t:power_amp(t,params['power_delta']))(y)
    return apply
"""
    (dest/'state.py').write_text(script)
    for b in (310052,685120):
        w=dict(np.load(base/f'scaled_{b}.npz'))
        for tag in ['both','power','k3','gauss','excess','corrected','replace']:
            path='power' if tag in ('both','power','k3') else 'structure'
            v=np.load(root/f'{path}.npz')[tag]
            assert abs(v[17:]).sum()<.48
            np.savez(dest/f'{tag}_{b}.npz',**w,power_delta=v[:17],power_flow=v[17:])
if __name__=='__main__':export()
