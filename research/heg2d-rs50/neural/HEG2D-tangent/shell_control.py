# SPDX-License-Identifier: Apache-2.0
"""Separate nonzero contact slope from a zero-slope shell at the output."""
import arms
from kernel35 import *

def split(x,k):
    n,r,up,L=box(k)
    quarter=gauss(x,L,up,r/4)
    core=gauss(x,L,up,.08*r)
    return tuple(np.stack([0*a,a,b,a-b],axis=-1) for a,b in zip(quarter,core))

def run(k):
    raw=raw_data(k)['rows']
    f=raw.reshape(-1,raw.shape[-1])
    old_fn=arms.cusps
    try:
        arms.cusps=split
        z=np.vstack([arms.batch(k,f[i:i+32]) for i in range(0,len(f),32)])
    finally:
        arms.cusps=old_fn
    z=z.reshape(*raw.shape[:2],2,4,2)
    if k in development:
        a=np.load('cache/'+k+'_draws_cusp.npz')['z']
        np.testing.assert_allclose(z[:,:,:,:2],a[:,:,:,:2],atol=1e-7,rtol=0)
    else:
        a=np.load('observations/'+k+'.npz')['z']
        np.testing.assert_allclose(z[:,:,:,:2],a[[4,6,5,7]].transpose(1,2,0,3).reshape(*z.shape[:3],2,2),atol=1e-7,rtol=0)
    np.savez_compressed('cache/'+k+'_shell.npz',z=z)
    out={}
    for j,label in enumerate(arms.families):
        a=z[:,:,j]
        d={name:change(a[:,:,t],a[:,:,s],True) for name,t,s in
           [('quarter',1,0),('core',2,0),('shell',3,0),('core_on_shell',1,3)]}
        out[label]=d
        print(k,label,np.round([b['gain'] for b in d.values()],3).ravel(),flush=True)
    return out

if __name__=='__main__':
    keys=development+new+test
    save('shell.json',{k:run(k) for k in keys})
