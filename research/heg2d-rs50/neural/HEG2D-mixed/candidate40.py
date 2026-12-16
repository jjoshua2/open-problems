# SPDX-License-Identifier: Apache-2.0
"""Research adapter for the fixed 21/40 rule. Use JAX x64 and models/21_P_21_0_40/params.npz."""
from state import adapter,wrap
from response import reciprocal


def build(instance):
    p=instance['params']
    if (p['N_up'],p['N_dn'],p['rs'])!=(21,0,40):
        raise ValueError('requires 21 polarized electrons at rs=40')
    return wrap(instance,adapter(True).build(instance),reciprocal(40))


def build_radial(instance):
    """Optional radial Jastrow difference selected at 21/40 only."""
    import jax.numpy as j
    import numpy as np
    p=instance['params']
    if (p['N_up'],p['N_dn'],p['rs'])!=(21,0,40):
        raise ValueError('requires 21 polarized electrons at rs=40')
    base=adapter(True).build(instance)
    i,h=np.triu_indices(21,1)
    L=40*np.sqrt(21*np.pi)
    def radial(x):
        z=x.reshape(-1,21,2)
        d=L/j.pi*j.linalg.norm(j.sin(j.pi*(z[:,i]-z[:,h])/L),axis=-1)
        return j.sum(d*j.exp(-d**2/160),axis=1)/3
    def inner(params,x):
        sign,val=base(params,x)
        return sign,val-radial(x)
    app=wrap(instance,inner,reciprocal(40))
    def apply(params,y):
        sign,val=app(params,y)
        return sign,val+radial(y)
    return apply
