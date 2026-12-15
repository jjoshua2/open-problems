# SPDX-License-Identifier: Apache-2.0
"""Wrap state_learned.build. Use the archived low_spin checkpoint for the joint state."""
import jax
import jax.numpy as j
import numpy as np
import state_learned


def build(instance):
    evaluate = state_learned.build(instance)
    k = j.asarray(2*np.pi*np.array([(0,1),(1,-1),(1,0),(1,1)],dtype=float))
    p = k/j.linalg.norm(k,axis=1)[:,None]*j.asarray([.5,-1.,.5,-1.])[:,None]
    length = np.sqrt(26*np.pi)*50
    spin = j.where(j.arange(26)<13,1.,-1.)[:,None]

    def inverse(x):
        x = x.reshape(26,2)/length
        def iteration(i,y):
            phases = y@k.T
            c,s = spin*j.cos(phases),spin*j.sin(phases)
            return x-.0035*((s*c.mean(0)-c*s.mean(0))@p)
        return jax.lax.fori_loop(0,16,iteration,x).reshape(52)*length

    def apply(params,x):
        return evaluate(params,jax.vmap(inverse)(x))
    return apply
