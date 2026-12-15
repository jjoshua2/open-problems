# SPDX-License-Identifier: Apache-2.0
"""Compare each inverse adapter to derivatives of its forward transformation."""
import importlib
from multi import *
from gaussian_multi import kernel
from move import L
import json
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
def verify():
    alpha=json.loads((root/'tune.json').read_text())['scale']
    state=importlib.import_module('response2.tuned.state')
    instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
    base=jax.jit(state.build_scaled(instance))
    trial=jax.jit(state.build(instance))
    @jax.jit
    def energies(w,x,y):
        def log0(z):
            return base(w,(z*L)[None])[1][0]+(-2*alpha*state.real_kernel(z)[0])
        g,h=jax.grad(log0)(x),jax.hessian(log0)(x)
        f=lambda z:state.real_push(z)
        a=j.linalg.inv(jax.jacfwd(f)(x))
        r=a.T@g
        d=jax.hessian(lambda z:r@f(z))(x)
        kin=-(j.trace(a.T@(h-d)@a)+r@r)/DEN
        log=lambda z:trial(w,(z*L)[None])[1][0]
        t=jax.grad(log)(y)
        return kin,-(j.trace(jax.hessian(log)(y))+t@t)/DEN,t
    rows=[]
    for s,b in zip(confirm,[310052,685120]):
        z=np.load(root/f'base{s}.npz')
        x,u,v=[z[k][::1200] for k in ('x','u','v')]
        for name in ['scaled']:
            w=dict(np.load(root/f'tuned/{name}_{b}.npz'))
            mapped=x.copy()
            for i in range(3):
                U,g,h,d=kernel(mapped,v)
                if i==0:
                    pred=u[0]-384*alpha*np.pi**2*g[0]
                    amp=-2*alpha*U
                pred=np.linalg.solve(np.eye(52)+h[0],pred)
                mapped+=g.reshape(x.shape)
            np.testing.assert_allclose(mapped.reshape(-1,52),jax.vmap(lambda z:state.real_push(z))(j.asarray(x.reshape(-1,52))),atol=1.e-13,rtol=0)
            so,lo=base(w,j.asarray(x.reshape(-1,52)*L))
            perm=mapped.copy()
            perm[:,[1,2]]=perm[:,[2,1]]
            wrap=mapped.copy()
            wrap[:,1,0]+=1
            variants=np.vstack([mapped,perm,wrap,(mapped+[.21,.31])%1,mapped[:,:,::-1]])
            sign,lv=trial(w,j.asarray(variants.reshape(-1,52)*L))
            np.testing.assert_array_equal(sign,np.r_[so,-so,so,so,so])
            err=float(abs(lv.reshape(5,-1)-(lo+amp)).max())
            assert err<1e-8
            k1,k2,grad=energies(w,x[0].ravel(),mapped[0].ravel())
            assert abs(k1-k2)<1e-10
            graderr=float(np.max(abs(grad-pred)))
            assert graderr<1.e-7,graderr
            row=dict(seed=s,gradient=graderr,tag=name,logpsi=err,kinetic=float(abs(k1-k2)))
            rows.append(row)
            print(row,flush=True)
    (root/f'tuned/checks.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':verify()
