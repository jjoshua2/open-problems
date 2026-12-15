# SPDX-License-Identifier: Apache-2.0
"""Independent finite-difference validation of spin_response.py."""
import numpy as np
from spin_response import derivatives, read, refit, basis, DEN, N, norm, k, mask, counts, spin
from spin_map import STEP, change, field
from move import potential


def motion(y,t):
    coeff = mask@(t/counts)
    keep = coeff!=0
    h = k[keep]
    p = h*(coeff[keep]/norm[keep])[:,None]
    z = np.exp(1j*(y@h.T))*spin[None,:,None]
    return (z*z.mean(1,keepdims=True).conj()).imag@p


def matrix(y,t):
    coeff = mask@(t/counts)
    h = k[coeff!=0]
    tns = (h[:,:,None]*h[:,None,:]).reshape(-1,4)
    phase = y@h.T
    pairs = np.cos(phase[:,:,None,:]-phase[:,None,:,:])
    b = ((pairs*(coeff[coeff!=0]/norm[coeff!=0]))@tns)/N
    b *= (spin[:,None]*spin[None,:])[None,:,:,None]
    a = -b.reshape(len(y),N,N,2,2).transpose(0,1,3,2,4).reshape(len(y),52,52)
    idx = 2*np.arange(N)
    diag = b.sum(2)
    for i in range(2):
        for j in range(2):
            a[:,idx+i,idx+j] += diag[:,:,2*i+j]
    return a+np.eye(52)


def finite(y,g,params):
    d,t = params[:8],params[8:]
    f,df,_ = basis(y)
    dg = df@d
    h = g+dg
    x = y+motion(y,t)
    a = matrix(y,t)
    sign,log = np.linalg.slogdet(a)
    assert np.all(sign==1)
    u = np.linalg.solve(a.transpose(0,2,1),h[...,None])[...,0]
    v = g.reshape(y.shape)
    eps = 1.e-5/np.maximum(1.,abs(v).max(axis=(1,2),keepdims=True))
    plus,minus = [np.linalg.slogdet(matrix(y+s*eps*v,t))[1] for s in (1,-1)]
    dlog = (plus-minus)/(2*eps.ravel())
    corr = (dg*dg+(u-h)*(u+h)).sum(1)-dlog
    return np.column_stack([2*f@d+log,corr/DEN+potential(x)-potential(y)])


def check():
    _,x,g,d = read(310052,771201)
    y = x[:12]
    _,_,g = refit(y,g[:12],d)
    l,ll,c,cc = derivatives(y,g)
    rng = np.random.default_rng(33618)
    old = np.zeros(16)
    old[8:10] = [STEP,-2*STEP]
    np.testing.assert_allclose(motion(y,old[8:]),STEP*field(y),rtol=0,atol=1e-14)
    np.testing.assert_allclose(finite(y,g,old),np.column_stack(change(y,g,STEP)),rtol=0,atol=1e-12)
    for i in range(4):
        p = rng.normal(size=16)*np.repeat([.03,.002],8)
        h = .04
        a,b = finite(y,g,h*p),finite(y,g,-h*p)
        pred1 = np.column_stack([l@p,c@p])
        pred2 = np.column_stack([np.einsum("i,nij,j->n",p,r,p) for r in (ll,cc)])
        for u,v in (((a-b)/(2*h),pred1),((a+b)/(h*h),pred2)):
            err = abs(u-v).max(0)
            print(err)
            assert err[0]<1e-6 and err[1]<1e-9


if __name__=="__main__":
    check()
