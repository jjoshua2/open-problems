# SPDX-License-Identifier: Apache-2.0
"""Finite compositions, controls and power-matching statistics."""
from multi import *
from grid import energy
def active_fields(x,v,p,sel):
    mask=np.isin(ids,sel)
    k=waves[mask]; ix=ids[mask]
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2) and v.shape==(n,52)
    coef=np.ascontiguousarray(p/scale,dtype=float)
    assert coef.shape==(M,) and not np.any(coef[np.setdiff1d(np.arange(M),sel)])
    f=np.zeros((n,M));g=np.zeros((n,M,52))
    h=np.zeros((n,52,52));d=np.zeros_like(h)
    fn(n,len(k),M,1,*(a.ctypes.data for a in (k,ix,coef,x,v,f,g,h,d)))
    return f,g,h,d
def paths(row,theta,n,targets,measurement=False,continuous=False):
    x,u,v,e,w,log=row
    a,p=np.split(theta,2)
    sel=np.flatnonzero(abs(a)+abs(p))
    assert abs(p).sum()/n<.65
    ans=[]
    for j in range(1,max(targets)+1):
        f,g,h,d=active_fields(x,v,p/n,sel)
        if j==1:
            F=f[:,sel]
            if continuous:r=u[:,:,None]
            else:
                amp=(a@g)[...,None]*(np.array(targets)/n)
                r=u[:,:,None]+amp
            delta=-(u*u).sum(1)[:,None]
            if not continuous:delta=delta-2*(v[:,:,None]*amp).sum(1)
        if continuous:
            b=a@g/n
            r=r+b[...,None]
            delta-=2*(v*b).sum(1)[:,None]
            log=log+2*(f@a)/n
        x=x+((p/scale/n)@g).reshape(x.shape)
        A=h+np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log=log+l
        delta-=(inv*d).sum((1,2))[:,None]
        if j in targets:
            idx=0 if continuous else targets.index(j)
            E=e+1e6*((delta[:,idx]+(r[:,:,idx]**2).sum(1))/DEN+energy(x)-w)
            L=log if continuous else log+2*(F@a[sel])*(j/n)
            ans.extend([L,E])
            if measurement:
                Y=active_fields(x,v,np.zeros(M),sel)[0][:,sel]
                ans.extend([F,Y])
    return tuple(ans)
def stats(z):
    L,E=z[:2]
    w=np.exp(L-L.max()); w/=w.sum()
    return w@E,1/(len(w)*w.dot(w))
def batch(row,theta,n,targets,measurement=False,continuous=False):
    return parts(row,lambda s:paths(s,theta,n,targets,measurement,continuous),100)
