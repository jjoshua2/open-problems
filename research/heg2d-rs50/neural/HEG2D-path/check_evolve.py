# SPDX-License-Identifier: Apache-2.0
"""Compare each inverse adapter to derivatives of its forward transformation."""
import importlib
from multi import *
from evolve import kernel,out,direct
from move import L
import json
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
def verify(tag):
    spec=importlib.util.spec_from_file_location('state',out/tag/'state.py')
    state=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
    base=jax.jit(state.build_scaled(instance))
    trial=jax.jit(state.build(instance))
    @jax.jit
    def energies(w,x,y):
        def log0(z):
            return base(w,(z*L)[None])[1][0]+state.trajectory(z)[1]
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
    for s,b in zip(direct[:2],[310052,685120]):
        z=np.load(out/f'base{s}.npz')
        x,u,v=[z[k][::1200] for k in ('x','u','v')]
        for name in ['scaled']:
            w=dict(np.load(out/tag/f'{name}_{b}.npz'))
            mapped=x.copy()
            pred=u[0].copy()
            amp=np.zeros(len(x))
            for i in range(state.DEPTH):
                U,g,h,d=kernel(mapped,v,state.BETA)
                a=state.A0 if i==0 else state.A1/(state.DEPTH-1)
                pred-=384*state.BETA*a*np.pi**2*g[0]
                if tag=='split':
                    V,f,_,_=kernel(mapped,v,1.)
                    b1=state.C0 if i==0 else state.C1/(state.DEPTH-1)
                    pred-=384*b1*np.pi**2*f[0]
                    amp-=2*b1*V
                amp-=2*a*U
                pred=np.linalg.solve(np.eye(52)+1.5*h[0],pred)
                mapped+=1.5*g.reshape(x.shape)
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
            row=dict(seed=s,gradient=graderr,tag=tag,logpsi=err,kinetic=float(abs(k1-k2)))
            rows.append(row)
            print(row,flush=True)
    (out/tag/f'checks.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':
    import sys
    verify(sys.argv[1])
