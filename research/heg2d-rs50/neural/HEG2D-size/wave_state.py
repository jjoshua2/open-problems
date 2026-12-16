# SPDX-License-Identifier: Apache-2.0
"""Source-only state for the new shells. Use JAX x64 and Cartesian bohr."""
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
import numpy as np
from scipy.special import erfc
from jax.scipy.special import erf
from base import box,tau50
import wave_forecast as wf
from size_checks import build_base
from verify_state import build as quarter

def generate(name):
    return wf.trial(wf.keys[name])[:2]

def builder(k,flat):
    n,r,up,L=box(k)
    tau=tau50*(r/50)**1.5
    s=tau*(1+r/20)
    v=np.array([(i,j) for i in range(33) for j in range(-32,33) if i or j>0])
    g=2*np.pi*np.linalg.norm(v,axis=1)/L
    x=(g*r)**2/4
    w=-s*2*np.pi/(L*L*g)*erfc(2*np.sqrt(tau)*g)*np.exp(-x)*x
    if flat:w*=1-x/3
    keep=np.abs(w)>2.e-17
    v,w=v[keep],w[keep]
    i,j=np.triu_indices(n,1)
    def log_change(q):
        y=q.reshape(n,2)
        z=y[i]-y[j]
        d=L*jnp.linalg.norm(z-jnp.round(z),axis=1)
        W=-s*jnp.sum((erf(d/(4*np.sqrt(s)))-erf(d/(4*np.sqrt(tau))))/d)
        phase=2*jnp.pi*y@v.T
        return W+w@(jnp.cos(phase).sum(0)**2+jnp.sin(phase).sum(0)**2-n)
    return log_change

def build(instance):
    k=instance['instance_id'].split('square_')[-1]
    if k not in wf.keys.values() or wf.trial(k)[0]!=instance:raise ValueError('outside tested family')
    n,r,up,L=box(k)
    log_change=jax.vmap(builder(k,up<n))
    def inner(inst):
        base=build_base(inst)
        def apply(p,q):
            sign,v=base(p,q)
            return sign,v+log_change(q/L)
        return apply
    return quarter(instance,inner)
