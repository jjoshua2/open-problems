"""Screen three-dimensional polynomial subspaces on training samples only."""
import json
from pathlib import Path
import sys

import numpy as np
import scipy.linalg as la


def matrices(files):
    X,Y=[],[]
    for path in files:
        z=np.load(path)
        q=z['o']
        info=json.loads(str(z['info']))
        tw=np.load(info['state'])['tw']
        t,m,_,s,w=tw[:5]
        u=q[...,0]-m
        v=q[...,2]+u*u-w
        f=q[...,3,None]
        x=np.stack([np.ones_like(u),-t*u,s*v],axis=-1)/f
        y=np.stack([u,-t*(v+w),s*(z['basis']-m*v)],axis=-1)/f
        p=np.array([1,info['scale'],info['quadratic']])
        np.testing.assert_allclose(x@p,1,atol=1.e-9)
        np.testing.assert_allclose(y@p,q[...,4]-m,atol=1.e-7)
        X.append(x)
        Y.append(y)
    x=np.concatenate(X)
    y=np.concatenate(Y)
    S=x.transpose(0,2,1)@x
    H=x.transpose(0,2,1)@y
    V=y.transpose(0,2,1)@y
    return S,(H+H.transpose(0,2,1))/2,V,m


def solve(files):
    S,H,V,m=matrices(files)
    def metrics(t,r):
        p=np.array([1,t,r])
        b=p@S@p
        a=p@H@p
        c=p@V@p
        e=a.sum()/b.sum()
        se=np.std(a-e*b,ddof=1)/b.mean()/np.sqrt(len(b))
        return (e+m)/196,se/196,(c.sum()/b.sum()-e*e)/196

    h=H.sum(0)
    s=S.sum(0)
    v=V.sum(0)
    energy=la.eigh(h,s)[0][0]
    for lam in [0,.01,.03,.06,.1,.2,.5,1,10]:
        p=la.eigh(h+lam*(v-2*energy*h+energy**2*s),s)[1][:,0]
        t,r=p[1:]/p[0]
        print('%6.2f  %.4f %.4f   %.7f +/- %.7f   %.5f'%(lam,t,r,*metrics(t,r)))
    for a,b in [(1,1),(.85,.85),(.84,.68),(.8,.55),(.75,.45)]:
        print(' fixed  %.4f %.4f   %.7f +/- %.7f   %.5f'%(a,b,*metrics(a,b)))


if __name__=='__main__':
    solve(sys.argv[1:])
