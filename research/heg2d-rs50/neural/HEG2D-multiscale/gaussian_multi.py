# SPDX-License-Identifier: Apache-2.0
"""Cutoff-free reciprocal kernel evaluated via Poisson summation in real space."""
from multi import *
from grid import energy
from replay_triads import pair
import sys
gauss=CDLL(str((root/'gauss.so').resolve())).gauss
gauss.argtypes=[c_int]+[c_void_p]*6
gauss.restype=None
def kernel(x,v):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2) and v.shape==(n,52)
    U=np.zeros(n);g=np.zeros((n,52));h=np.zeros((n,52,52));d=np.zeros_like(h)
    gauss(n,*(a.ctypes.data for a in (x,v,U,g,h,d)))
    return U,g,h,d
def check():
    x,_,v,*_=block(data(642817),slice(0,6))
    U,g,h,d=kernel(x,v)
    k=np.array([(i,j) for i in range(14) for j in range(-13,14) if i or j>0])
    w=np.exp(-.25*(k*k).sum(1))
    ph=np.exp(2j*np.pi*(x@k.T));rho=ph.sum(1)
    u=(abs(rho)**2)@w/26
    diff=-2*(ph*rho[:,None].conj()).imag*w/26
    pred=(diff@(2*np.pi*k)).reshape(-1,52)/(192*np.pi**2)
    np.testing.assert_allclose(u,U,atol=1e-12,rtol=0)
    np.testing.assert_allclose(pred,g,atol=1e-13,rtol=0)
    t=1e-7
    a,b,c,e=[kernel(x+t*r*v.reshape(x.shape),v) for r in [1.,-1.,.5,-.5]]
    diff=lambda i:(8*(c[i]-e[i])-(a[i]-b[i]))/(6*t)
    np.testing.assert_allclose(diff(1),(h@v[...,None])[...,0],atol=1e-8,rtol=1e-8)
    np.testing.assert_allclose(diff(2),d,atol=2.e-7,rtol=1e-8)
    print('Poisson and directional checks passed',np.max(abs(u-U)),np.max(abs(pred-g)),flush=True)
def trajectory(row,validate=False):
    x,u,v,e,w,log=row
    out=[]
    for j in range(1,6):
        U,g,h,d=kernel(x,v)
        if j==1:
            B=-384*np.pi**2*g
            init=U
            r=np.stack([u,B],axis=2)
            delta=-(u*u).sum(1)
            lin=-2*(v*B).sum(1)
        x=x+g.reshape(x.shape)
        A=np.eye(52)+h
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log=log+l
        delta-=(inv*d).sum((1,2))
        if j>=2:
            W=energy(x)
            if validate:np.testing.assert_allclose(W,potential(x),atol=2e-13,rtol=0)
            for alpha in ([1.,.95,1.05] if j==3 else [j/3.]):
                E=e+1e6*((delta+alpha*lin+((r[:,:,0]+alpha*r[:,:,1])**2).sum(1))/DEN+W-w)
                out.append(np.stack([log-4*alpha*init,E],axis=1))
    return np.stack(out,axis=1)
names=['gauss2','gauss','soft','strong','gauss4','gauss5']
def part(arg):
    s,i=arg
    z=block(data(s),slice(i,i+1200))
    return np.concatenate([trajectory(block(z,slice(j,j+100)),i+j==0) for j in range(0,1200,100)])
def run(seeds):
    with ProcessPoolExecutor(4) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            out=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(out).all()
            d={k:out[:,j].reshape(24,400,2) for j,k in enumerate(names)}
            np.savez_compressed(root/f'gauss{s}.npz',**d)
            if (root/f'scores{s}.npz').exists():
                y=np.load(root/f'scores{s}.npz')['previous']
                print(s,[round(pair(z,y)[0],4) for z in d.values()],flush=True)
if __name__=='__main__':
    check()
    run(dict(prior=first+last+archive,extra=confirm,all=new+archive)[sys.argv[1]])
