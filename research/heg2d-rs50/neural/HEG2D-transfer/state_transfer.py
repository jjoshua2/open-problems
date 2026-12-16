# SPDX-License-Identifier: Apache-2.0
"""Add the spacing-scaled 26-electron motion to an existing SJB or SJB+NJ state."""
import jax
import jax.numpy as j
import numpy as np

def wrap(instance,base):
    p=instance['params']
    N=int(p['N_up'])+int(p['N_dn'])
    rs=float(p['rs'])
    if not 21<=N<=74 or rs<=0:raise ValueError('Use the validated size range 21 through 74')
    L=np.sqrt(N*np.pi)*rs
    rate=N/26
    beta=j.array([.65,1.,1.6,2.5,4.,6.5])
    speed=j.array([0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325])
    pair=j.array([-1.1875422568607594,0.3532259180273676,0.49779092458922347,-0.2487840639887931,-1.0397898147253812,-0.9947287236442777])
    i,k=np.triu_indices(N,1)
    def field(x):
        X=x.reshape(N,2)
        d=X[i]-X[k]
        r=(d-j.round(d))[...,None]+j.arange(-2,3)
        w=j.exp(-4*j.pi**2*rate*beta[:,None,None,None]*r[None]**2)
        sums=w.sum(-1)
        U=4*j.pi/26*(sums[:,:,0]*sums[:,:,1]).sum(1)
        edge=-j.pi/156*j.einsum('b,bij->ij',speed,(w*r[None]).sum(-1)*sums[:,:,::-1])
        D=j.zeros_like(X).at[i].add(edge).at[k].add(-edge).ravel()
        return D,j.sqrt(rs/50)*(U@pair-5382.305237705831*rate*(D@D))
    def push(x):return jax.lax.fori_loop(0,8,lambda _,z:z+field(z)[0]/8,x)
    @jax.custom_jvp
    def recover(y):
        def invert(_,target):
            def step(state):
                n,x,_=state
                z=target-field(x)[0]/8
                return n+1,z,j.max(j.abs(z-x))
            def more(state):return (state[0]<160)&(state[2]>2.e-15)
            n,x,err=jax.lax.while_loop(more,step,(0,target,j.array(1.,dtype=y.dtype)))
            return j.where(err<1.e-12,x,j.nan)
        return jax.lax.fori_loop(0,8,invert,y)
    @recover.defjvp
    def derivative(primals,tangents):
        x=recover(primals[0])
        return x,j.linalg.solve(jax.jacfwd(push)(x),tangents[0])
    def apply(params,y):
        x=jax.vmap(recover)(y/L)
        sign,value=base(params,x*L)
        return sign,value+jax.vmap(lambda z:field(z)[1])(x)
    return apply,push,recover,field

def _base(filename,instance):
    import importlib.util
    from pathlib import Path
    spec=importlib.util.spec_from_file_location('transfer_base',Path(__file__).with_name(filename))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.build(instance)

def build(instance):
    return wrap(instance,_base('state_ext_lean.py',instance))[0]

def build_neural(instance):
    return wrap(instance,_base('state_ext_nj.py',instance))[0]
