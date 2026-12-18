"""Portable 3D sixth-order correction using the parent SJB + fixed spectrum."""
from pathlib import Path
import json
import numpy as np
import state

def params_for(instance):
    p=state.params_for(instance,"combined")
    r=int(instance['params']['rs'])
    data=json.loads(Path(__file__).with_name('data').joinpath('models.json').read_text())
    def donor(x):return np.array(data[f'14_{x}']['6']['vec'])
    a,b=(30,60) if r<60 else (60,80)
    c=donor(a)+(donor(b)-donor(a))*((r-a)/(b-a))
    assert not np.any(c[:-1].reshape(4,8)[:,5:])
    p['correction']=np.zeros(56)
    p['sixth']=np.r_[c[:-1].reshape(4,8)[:,:5].ravel(),c[-1]]
    return p

def make(instance,xp=np):
    if instance['model']!='HEG3D':
        raise ValueError('3D only')
    base=state.make(instance,xp)
    r=float(instance['params']['rs'])
    k=2*np.pi/(14*4*np.pi/3)**(1/3)
    spin=np.arange(14)<7
    same=xp.asarray(spin[:,None]==spin[None,:])
    mask=xp.asarray(~np.eye(14,dtype=bool))
    def single(p,x):
        sign,b=base(p,x)
        c=p['sixth']
        q=x.reshape(14,3)*k/r
        dx=q[:,None]-q
        v=1-xp.cos(dx)
        t=(v+v**2/6+2*v**3/45).sum(2)/k**2
        s=xp.sin(dx)*(1+v/3+2*v**2/15)/k
        f=[]
        for w in (.48,.68,.95,1.35):
            g=xp.exp(-t/w**2)*mask
            f.extend([.5*(g*m).sum() for m in (same,~same)])
            a,h=[(g*m)[:,:,None]*s for m in (same,~same)]
            f.extend([(a.sum(1)**2).sum()-(a**2).sum(),(h.sum(1)**2).sum()-(h**2).sum(),
                      2*(a.sum(1)*h.sum(1)).sum()])
        z=xp.stack(f)@c[:-1]+c[-1]
        return sign,b+z/(1+(z/1.5)**6)**(1/6)
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance,jnp),in_axes=(None,0))
