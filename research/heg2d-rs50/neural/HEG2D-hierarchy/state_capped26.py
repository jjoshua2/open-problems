# SPDX-License-Identifier: Apache-2.0
"""Apply the same per-electron limit in the 26-electron fractional convention."""
import importlib.util
from pathlib import Path
import jax
import jax.numpy as j
import numpy as np

def wrap(instance,base):
    p=instance['params']
    L=float(p['rs'])*np.sqrt(26*np.pi)
    idx,k=np.triu_indices(26,1)
    same=(idx<13)==(k<13)
    def change(params,x):
        y=x.reshape(26,2)/L
        d=y[idx]-y[k]
        d-=j.round(d)
        t=2*j.linalg.norm(d,axis=-1)
        c=j.where(same[:,None],params['ec'][0],params['ec'][1])
        eta=j.minimum(0.,t-1)**3*j.sum(c*t[:,None]**j.arange(c.shape[-1]),axis=-1)
        e=eta[:,None]*d
        F=j.zeros_like(y).at[idx].add(e).at[k].add(-e)
        v=j.maximum(0.,.5*params['p'][16]*j.sum(F**2,axis=1)-4.)
        return j.sum(v/j.sqrt(1+(v/4)**2)-v)
    def apply(params,x):
        s,l=base(params,x)
        return s,l+jax.vmap(lambda r:change(params,r))(x)
    return apply

def build(instance):
    path=Path(__file__).resolve().parent.parent/'state_backflow.py'
    spec=importlib.util.spec_from_file_location('backflow26',path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return wrap(instance,m.build(instance))
