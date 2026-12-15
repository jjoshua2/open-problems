# SPDX-License-Identifier: Apache-2.0
"""Independent pointwise kinetic via direct differentiation of the exported state."""
from pathlib import Path
import time,importlib.util,sys
import numpy as np
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from nodebase import potential,L
root=Path('coupled')
def adapter(name):
    folder=Path('evolve/split') if name=='split' else root/name
    spec=importlib.util.spec_from_file_location('state',folder/'state.py')
    state=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    f=state.build(dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.)))
    @jax.jit
    def evalpoint(w,z):
        fn=lambda y:f(w,y[None])[1][0]
        r=jax.grad(fn)(z)
        t=j.trace(jax.hessian(fn)(z))
        return -(t+r@r)*1e6/52,r*L
    return evalpoint,folder
def run(name,stride,seeds):
    ev,folder=adapter(name)
    for s in seeds:
        start=time.time()
        while not (root/f'state{s}.npz').exists():time.sleep(2)
        z=np.load(root/f'state{s}.npz')
        w=dict(np.load(folder/f'scaled_{310052 if s%2 else 685120}.npz'))
        x,u,e=z['x'],z['u'],z['e']
        rows=[]
        for t,i in enumerate([10] if stride==0 else range(stride//2,9600,stride)):
            a=x[i]
            k,r=ev(w,a.ravel()*L)
            err=np.max(abs(np.asarray(r)-u[i]))
            assert err<1e-6,err
            val=float(k)+1e6*potential(a)/(26*L)
            rows.append([i,val,e[i],err])
            if t in [0,15,95,479]:print(s,t,val,err,time.time()-start,flush=True)
        if stride==0:continue
        np.save(root/f'direct{s}.npy',np.array(rows))
        print(s,len(rows),np.mean(rows,0),np.std(rows,0),time.time()-start,flush=True)
if __name__=='__main__':run('split',int(sys.argv[1]),list(map(int,sys.argv[2:])))
