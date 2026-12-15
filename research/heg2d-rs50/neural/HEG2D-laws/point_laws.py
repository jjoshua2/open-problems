# SPDX-License-Identifier: Apache-2.0
"""Small independent pointwise Laplacian check of full5 using its published adapter."""
from laws import *
import jax
import jax.numpy as j
import importlib.util
jax.config.update("jax_enable_x64",True)
from nodebase import potential as ewald
def sample(s):
    with np.load(out/f'phys{s}.npz') as z:
        x,u,v=[z[k][50::400] for k in ('x','u','v')]
    for j in range(5):
        g,H,_,f,b=fields(x,v)
        if not j:u=u+b.sum(2)
        u=np.linalg.solve(np.eye(52)+.2*H,u[...,None])[...,0]
        x=x+.2*g.reshape(x.shape)
    return x,u
if __name__=='__main__':
    folder=Path('path/full5')
    spec=importlib.util.spec_from_file_location('state',folder/'state.py')
    state=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    apply=state.build(dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.)))
    @jax.jit
    def values(p,z):
        # Independent symmetric finite differences of signed psi, in bohr.
        offsets=j.concatenate([j.zeros((1,52)),.08*j.eye(52),-.08*j.eye(52),.04*j.eye(52),-.04*j.eye(52)])
        sign,l=apply(p,z[None]+offsets)
        rel=(sign[1:]*sign[0]*j.exp(l[1:]-l[0])).reshape(4,52)
        k=-1.e6/52
        T=k*j.array([(rel[0]+rel[1]-2).sum()/.08**2,(rel[2]+rel[3]-2).sum()/.04**2])
        v=(4*(rel[2]-rel[3])/.08-(rel[0]-rel[1])/.16)*L/3
        return T,v
    start=time.time()
    for s in test[:2]:
        x,u=sample(s)
        w=dict(np.load(folder/f'scaled_{310052 if s%2 else 685120}.npz'))
        r=[]
        for j0,z in enumerate(x):
            T,v=values(w,z.ravel()*L)
            t0,t1=np.asarray(T)
            correction=(t1-t0)/3.
            err=abs(np.asarray(v)-u[j0]).max()
            E=t1+correction+1.e6*ewald(z)/(26*L)
            r.append([E,err,correction])
            if j0 in (0,3,23):print(s,j0,r[-1],time.time()-start,flush=True)
        np.save(out/f'point{s}.npy',r)
