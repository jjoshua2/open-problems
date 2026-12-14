# SPDX-License-Identifier: Apache-2.0
import importlib.util
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
spec=importlib.util.spec_from_file_location('qmbl_neural_base',Path(__file__).with_name('state_extended.py'))
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)

def build(instance):
    old=base.build(instance);n=26;L=np.sqrt(n*np.pi)*50
    centers=jnp.asarray([.18,.55,1.05,1.8,3.,5.]);widths=jnp.asarray([.23,.34,.50,.75,1.1,1.6]);spin=jnp.arange(n)<13
    same=spin[:,None]==spin[None,:];off=~jnp.eye(n,dtype=bool)
    def correction(p,x):
        x=x.reshape(n,2)/L;d=x[:,None,:]-x[None,:,:];s=n*jnp.sum(jnp.sin(jnp.pi*d)**2,axis=-1)/jnp.pi**2
        f=.5*jnp.exp(-.5*((s[...,None]-centers)/widths)**2)
        q=jnp.concatenate((jnp.sum(jnp.where((same&off)[...,None],f,0.),axis=1),jnp.sum(jnp.where((~same&off)[...,None],f,0.),axis=1)),axis=1)
        return jnp.sum(jnp.tanh(q@p['w']+p['bb'])@p['a'])
    def fn(p,x):
        s,l=old(p,x);return s,l+jax.vmap(lambda y:correction(p,y))(x)
    return fn
