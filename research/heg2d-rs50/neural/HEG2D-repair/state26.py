# SPDX-License-Identifier: Apache-2.0
"""Research adapters for the 26-electron neural backflow weights in ../bf2_frozen.npz."""
import jax
import jax.numpy as j
import numpy as np
import state_capped26
import state_response
import state_reciprocal

def build(instance):
    model=state_capped26.build(instance)
    def apply(p,x):
        return model({k:j.asarray(v) for k,v in p.items()},x)
    return apply

def build_spectral(instance):
    return state_response.wrap(instance,build(instance))[0]

def build_reciprocal(instance):
    return state_reciprocal.wrap(instance,build(instance))[0]

def build_total(instance):
    """Additional whole-system cap on the already capped log term."""
    base=build(instance)
    def apply(p,x):
        no_term=dict(p,p=j.asarray(p['p']).at[16].set(0.))
        sign,original=base(p,x)
        _,zero=base(no_term,x)
        v=j.maximum(original-zero-6.5,0.)
        return sign,original-v+v/j.sqrt(1.+v*v)
    return apply
