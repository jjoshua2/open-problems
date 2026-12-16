# SPDX-License-Identifier: Apache-2.0
"""Cross-check analytic local energies and the active cap using independent Cartesian Hessians."""
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from sample26 import np,params,wave,b,src,L
from energy26 import evaluate
import state_capped26
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50))
model=state_capped26.build(instance)
def run():
    for key in ('cap','zero'):
        r=np.load(key+'.npz')
        y=r['probes'][:,0]
        x=y[:4,:52].copy()
        points=np.vstack([x,.5+.14*(x-.5),.5+.25*(x-.5)])
        p=dict(np.load(src))
        if key=='zero':p['p'][16]=0.
        def one(p,z):
            log=lambda v:model(p,v[None])[1][0]
            g=jax.grad(log)(z)
            lap=j.trace(jax.hessian(log)(z))
            return -.5*(lap+g@g)/26
        calc=jax.jit(one)
        s,v=jax.jit(model)(p,points*L)
        err=[]
        peaks=[]
        for i,w in enumerate(points):
            a=w.reshape(26,2).copy()
            sign,log,peak=wave(a,params(),float(r['gain']),4.)
            peaks.append(peak)
            assert sign==s[i] and abs(log-v[i])<1.e-7
            e,f=evaluate(a,params(),np.array([4.]))
            est=e+r['gain']*f[0,1:].sum()
            independent=1.e6*(float(calc(p,w*L))+b.potential(a)/(26*L))
            err.append(abs(est-independent))
            np.testing.assert_allclose(est,independent,atol=1.e-4,rtol=1.e-9)
        assert max(peaks)>4.
        print(key,'ordinary and stressed max errors in microhartree/e',max(err[:4]),max(err[4:]),'peak',max(peaks),flush=True)
if __name__=='__main__':run()
