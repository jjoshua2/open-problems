# SPDX-License-Identifier: Apache-2.0
"""Unit-duration layer on the HEG2D-transfer states. Use JAX x64."""
import importlib.util
from pathlib import Path
import numpy as np
import jax
import jax.numpy as j
from jax.scipy.special import erf,erfc
from scipy.special import erfc as erfc_np

def adapter():
    path=Path(__file__).resolve().parent.parent/'HEG2D-transfer'/'state_transfer.py'
    spec=importlib.util.spec_from_file_location('curvature_transfer',path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

def wrap(instance,base,mixing=1.):
    if not 0<=mixing<=1:raise ValueError('mixing must be in [0,1]')
    pr=instance['params']
    n=int(pr['N_up'])+int(pr['N_dn'])
    rs=float(pr['rs'])
    L=rs*np.sqrt(np.pi*n)
    t=(np.pi*26*50**2/(2*5382.305237705831))*(rs/50)**1.5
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
        h=jax.jvp(D,(x,),(g,))[1]
        Q=-L**2/(2*t)*(g@g)
        C=-L**2/(2*t)*(g@h)
        return (1+mixing)*P+(1-mixing)*Q+6*mixing*C
    def apply(params,y):
        x=jax.vmap(recover)(y/L)
        sign,log=base(params,x*L)
        return sign,log+jax.vmap(amplitude)(x)
    return apply,amplitude

def build(instance):
    return wrap(instance,adapter()._base('state_ext_lean.py',instance))[0]

def build_neural(instance):
    return wrap(instance,adapter()._base('state_ext_nj.py',instance))[0]
