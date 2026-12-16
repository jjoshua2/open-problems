# SPDX-License-Identifier: Apache-2.0
"""Compact dipole and quadrupole term. Fractional coordinates on the input side."""
from refine_lock import *
def harmonics(k):
    n,r,up,L=box(k)
    def fn(x):
        x=x.reshape(n,2)
        a=j.asarray([.8,1.3,2.])
        phase=2*j.pi*(x[:,None]-x[None,:])
        h=L/(2*j.pi*r*a)
        w=j.exp(-2*h**2*(1-j.cos(phase)).sum(-1)[:,:,None])
        t=(j.sin(phase[:,:,0])+1j*j.sin(phase[:,:,1]))[:,:,None]*h
        def moment(x):
            m=(w*x).sum(1)
            e=m.real**2+m.imag**2
            return (4*e/(4+e)).sum(0)
        return j.stack([moment(t)[:2].sum(),-moment(t*t)@j.asarray([1.,1.,.5])])/4
    return fn

def build(instance):
    k=instance['instance_id'].split('square_')[-1]
    n,r,up,L=box(k)
    if r not in (30,50) or instance!=trial(r)[0]:raise ValueError('untested cell')
    flat=wave_state.builder(k,True)
    pair=harmonics(k)
    def change(x):
        return flat(x)+np.sqrt(r/30)*pair(x).sum()
    def inner(inst):
        base=build_base(inst)
        def apply(p,q):
            sign,val=base(p,q)
            return sign,val+jax.vmap(change)(q/L)
        return apply
    return wrap(instance,inner)
