# SPDX-License-Identifier: Apache-2.0
"""Independent log and gradient checks of the composed 26-electron adapters."""
from stress26 import jax,build,instance,np,L,features,fields
from state26 import build_reciprocal,build_spectral,build_total
from law import terms
from sample26 import params
from extrapolate import gradients

def run():
    p=dict(np.load('../bf2_frozen.npz'))
    x=np.load('cap.npz')['probes'][:4,0,:52].reshape(-1,26,2).copy()
    orig=build(instance)
    sign,log=orig(p,x.reshape(-1,52)*L)
    f,g=features(x,L,50.)
    u=gradients(x,params())
    for fn,name in [(build_spectral,'spectral'),(build_reciprocal,'reciprocal')]:
        y=x.copy()
        a=terms('26_P_13_13_50')[name]
        grad=u+g@a
        for _ in range(8):
            _,_,v,H,_=fields(y,u,1.)
            grad=np.linalg.solve(np.eye(52)+H/8,grad[...,None])[...,0]
            y+=v.reshape(y.shape)/8
        model=fn(instance)
        s,l=jax.jit(model)(p,y.reshape(-1,52)*L)
        np.testing.assert_array_equal(s,sign)
        dn=jax.jit(jax.grad(lambda z:model(p,z[None]*L)[1][0]))(y[0].ravel())
        err=float(abs(l-log-f@a).max())
        derr=float(abs(dn-grad[0]).max())
        print(name,err,derr,flush=True)
        assert err<1.e-8 and derr<1.e-6
        jax.clear_caches()
    zero=dict(p,p=p['p'].copy())
    zero['p'][16]=0.
    y=np.vstack([x,.5+(x-.5)*.14]).reshape(-1,52)*L
    old=orig(p,y)[1]
    ref=orig(zero,y)[1]
    new=jax.jit(build_total(instance))(p,y)[1]
    v=np.maximum(0.,old-ref-6.5)
    np.testing.assert_allclose(new,old-v+v/np.sqrt(1+v*v),rtol=0.,atol=1.e-8)
    assert np.max(new-ref)<=7.5 and np.max(old-ref)>7.5
if __name__=='__main__':run()
