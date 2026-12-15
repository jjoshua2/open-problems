# SPDX-License-Identifier: Apache-2.0
"""Verify the Laplacian via the forward-map second derivative identity."""
from flow_check import *
import time
@jax.jit
def baseline(p,x):
    log0=lambda y:old(p,(y*L)[None])[1][0]
    g=jax.grad(log0)(x)
    h=jax.hessian(log0)(x)
    t=p['triad_flow']
    inv=j.linalg.inv(jax.jacfwd(forward)(x,t))
    r=inv.T@g
    d=jax.hessian(lambda y:r@forward(y,t))(x)
    return -(j.trace(inv.T@(h-d)@inv)+r@r)/DEN
@jax.jit
def kinetic(p,x):
    log=lambda y:new(p,(y*L)[None])[1][0]
    r=jax.grad(log)(x)
    return -(j.trace(jax.hessian(log)(x))+r@r)/DEN
def run():
    rows=[]
    for s,b in [(642891,310052),(642892,685120)]:
        x=np.load(folder/f'prep{s}.npz')['x'][::1600]
        for tag,p in dict(np.load(folder/'frozen.npz')).items():
            w=dict(np.load(folder/f'states/{tag}_{b}.npz'))
            dummy=np.zeros((len(x),52))
            y=maps(x,dummy,dummy,p)[0]
            for i,(a,z) in enumerate(zip(x,y)):
                expected=float(baseline(w,a.ravel()))
                actual=float(kinetic(w,z.ravel()))
                err=abs(actual-expected)
                print(s,tag,i,expected,actual,err,flush=True)
                assert err<1.e-10
                rows.append(dict(seed=s,tag=tag,index=i*1600,direct=actual,forward=expected,error=err))
    (folder/'kinetic.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':run()
