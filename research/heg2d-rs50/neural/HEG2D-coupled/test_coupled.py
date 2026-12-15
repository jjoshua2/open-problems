# SPDX-License-Identifier: Apache-2.0
"""Directional tests for local Taylor coefficients, spin symmetries and zero-mean fields."""
from eval_coupled import *
def verify():
    row=block(get(train[0]),slice(0,8))
    x,u,v,e,w,log=row
    U,g,h,d=fields(x,v)
    F,G=amplitudes(U,g,h)
    rng=np.random.default_rng(330)
    l,ll,c,cc=deriv(row)
    np.testing.assert_allclose(controls(x,u),np.trace(h,axis1=2,axis2=3)+2*(g*u[:,None]).sum(2),rtol=0,atol=3e-12)
    perm=np.r_[np.arange(13,26),np.arange(13)]
    z=fields(x[:,perm],v.reshape(x.shape)[:,perm].reshape(-1,52))
    np.testing.assert_allclose(z[0],U,rtol=0,atol=1.e-12)
    np.testing.assert_allclose(z[1].reshape(-1,M,26,2),g.reshape(-1,M,26,2)[:,:,perm],rtol=0,atol=1.e-14)
    t=1e-7
    def field(a):
        y=fields(x+a*v.reshape(x.shape),v)
        return amplitudes(*y[:3])[0]
    derivative=(8*(field(t/2)-field(-t/2))-(field(t)-field(-t)))/(6*t)
    np.testing.assert_allclose(derivative,(G@v[...,None])[...,0],rtol=1.e-7,atol=2.e-6)
    for _ in range(3):
        a=rng.standard_normal(P+M)*.08
        def evaluate(t):
            y=integrate(row,t*a[P:],1,'full')
            return objective(t*a[:P],y,False)-np.c_[log,e]
        t=.02
        a1,b1,a2,b2=[evaluate(q) for q in [t,-t,t/2,-t/2]]
        first=(8*(a2-b2)-(a1-b1))/(6*t)
        second=(16*(a2+b2)-(a1+b1))/(3*t*t)
        z=l@a-2*(2*np.pi-13)*a[:M].sum()
        for obs,ref in [(first,np.c_[z,c@a]),(second,np.c_[a[P:]@ll@a[P:],a@cc@a])]:
            print(np.max(abs(obs-ref),0))
            np.testing.assert_allclose(obs,ref,atol=2.e-6,rtol=1.e-5)
if __name__=='__main__':verify()
