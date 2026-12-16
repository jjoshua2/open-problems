# SPDX-License-Identifier: Apache-2.0
"""Kernel derivatives and a conservative bound on the displacement Jacobian."""
from angular import *
def contraction(n,rate):
    # Relative Hessian eigenvalues for each separation, before the common -pi/156.
    b=4*np.pi**2*rate*np.array([.65,1.,1.6,2.5,4.,6.5])
    grid=np.arange(5001)[:,None]*.0001
    f=np.exp(-grid*b)
    # Both eigenvalues have Lipschitz constant at most 3*b in squared distance.
    central=max(abs(f@par).max(),abs(((1-2*grid*b)*f)@par).max())+.00015*b@abs(par)
    # Each noncentral shifted vector has squared norm at least (k^2+l^2)/4.
    tail=0.
    for k in range(-2,3):
        for l in range(-2,3):
            if k==0 and l==0:continue
            t=b*(k*k+l*l)/4
            assert np.min(t)>1.5
            tail+=((2*t-1)*np.exp(-t))@abs(par)
    return (central+tail)*n*np.pi/156/8
rng=np.random.default_rng(94217)
for s in order:
    n,rs,L=dims(s)
    bound=max(contraction(n,n/26),contraction(n,1.))
    assert bound<1.
    x=rng.random((2,n,2))
    v=rng.normal(size=(2,n*2))
    v/=np.linalg.norm(v,axis=1)[:,None]
    F,B=allfeatures(x,rs)
    eps=2.e-6
    dx=v.reshape(x.shape)*eps
    diff=(allfeatures(x+dx,rs)[0]-allfeatures(x-dx,rs)[0])/(2*eps)
    np.testing.assert_allclose(diff,(v[:,None]@B)[:,0],rtol=2.e-7,atol=3.e-7)
    np.testing.assert_allclose(B.reshape(2,n,2,-1).sum(1),0,atol=1.e-9)
    _,_,g,H,D=fields(x,v,n/26)
    fd=(fields(x+dx,v,n/26)[3]-fields(x-dx,v,n/26)[3])/(2*eps)
    np.testing.assert_allclose(D,fd,rtol=1.e-6,atol=1.e-8)
    print(s,'step bound',round(bound,5),'gradient error',abs(diff-(v[:,None]@B)[:,0]).max())
