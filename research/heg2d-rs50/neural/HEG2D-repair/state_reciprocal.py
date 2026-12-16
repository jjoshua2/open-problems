# SPDX-License-Identifier: Apache-2.0
"""Fixed density-dependent P + Q weights. Adapted from HEG2D-hierarchy/state_response.py."""
from law import multipliers
import importlib.util
from pathlib import Path
import numpy as np
import jax
import jax.numpy as j
from jax.scipy.special import erf,erfc
from scipy.special import erfc as erfc_np

def adapter(capped=False):
    root=Path(__file__).resolve().parent
    path=root.parent/'HEG2D-hierarchy'/'state_capped.py' if capped else root.parent/'HEG2D-transfer'/'state_transfer.py'
    spec=importlib.util.spec_from_file_location('response_state',path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

def wrap(instance,base,spin=False):
    pr=instance['params']
    n=int(pr['N_up'])+int(pr['N_dn'])
    rs=float(pr['rs'])
    L=rs*np.sqrt(np.pi*n)
    t=(np.pi*26*50**2/(2*5382.305237705831))*(rs/50)**1.5
    p,q=multipliers(rs,(int(pr["N_up"])-int(pr["N_dn"]))/n,spin)
    alpha=L/(4*np.sqrt(t))
    _,push,recover,field=adapter().wrap(instance,base)
    def D(x):return field(x)[0]
    i,k=np.triu_indices(n,1)
    images=j.array([(a,b) for a in range(-2,3) for b in range(-2,3) if a or b])
    modes=np.array([(a,b) for a in range(8) for b in range(-7,8) if a or b>0])
    hn=np.linalg.norm(modes,axis=1)
    weights=j.asarray(erfc_np(np.pi*hn/3.5)/hn)
    def amplitude(x):
        y=x.reshape(n,2)
        d=y[i]-y[k]
        d=d-j.round(d)
        r=j.linalg.norm(d,axis=1)
        rim=j.linalg.norm(d[:,None,:]+images[None,:,:],axis=2)
        real=j.sum((erf(alpha*r)-erf(3.5*r))/r)+j.sum(erfc(3.5*rim)/rim)
        phase=2*j.pi*(y@modes.T)
        rho2=j.cos(phase).sum(0)**2+j.sin(phase).sum(0)**2
        P=-t*(real+weights@(rho2-n))/L
        g=D(x)
        return p*P-q*L**2/(2*t)*(g@g)
    def apply(params,y):
        x=jax.vmap(recover)(y/L)
        sign,log=base(params,x*L)
        return sign,log+jax.vmap(amplitude)(x)
    return apply,amplitude

def build(instance):
    return wrap(instance,adapter(True).build(instance))[0]

def build_spin(instance):
    return wrap(instance,adapter(True).build(instance),True)[0]

def build_neural(instance):
    return wrap(instance,adapter(True).build_neural(instance))[0]
