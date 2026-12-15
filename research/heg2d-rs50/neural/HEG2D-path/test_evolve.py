# SPDX-License-Identifier: Apache-2.0
"""Fourier identity, contraction factors and directional derivatives."""
from evolve import *
def test():
    x,_,v,*_=block(data(trainids[0]),slice(0,5))
    k=np.array([(i,j) for i in range(26) for j in range(-25,26) if i or j>0])
    ph=np.exp(2j*np.pi*(x@k.T));rho=ph.sum(1)
    k2=(k*k).sum(1)
    for b in [.6,1.,1.5,2.,2.5,3.]:
        U,g,h,d=kernel(x,v,b)
        w=np.exp(-.25*k2/b)/b
        u=(abs(rho)**2)@w/26+13*(1/b-1)
        # The C++ diagonal includes only the zero image. Other self images add a constant.
        u-=2*np.pi*((1+2*np.exp(-4*np.pi**2*b))**2-1)
        diff=-2*(ph*rho[:,None].conj()).imag*w/26
        pred=(diff@(2*np.pi*k)).reshape(-1,52)/(192*np.pi**2*b)
        np.testing.assert_allclose(u,U,atol=1e-12,rtol=0)
        np.testing.assert_allclose(pred,g,atol=1e-13,rtol=0)
        bound=(k2@w)/(48*b)
        assert 1.5*bound<.786
        t=1e-7
        r,s,p,q=[kernel(x+t*a*v.reshape(x.shape),v,b) for a in [1.,-1.,.5,-.5]]
        deriv=lambda i:(8*(p[i]-q[i])-(r[i]-s[i]))/(6*t)
        np.testing.assert_allclose(deriv(1),(h@v[...,None])[...,0],atol=1e-8,rtol=1e-8)
        np.testing.assert_allclose(deriv(2),d,atol=2.e-7,rtol=1e-8)
        print(b,1.5*bound,np.max(abs(u-U)),np.max(abs(pred-g)))
if __name__=='__main__':test()
