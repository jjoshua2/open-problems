# SPDX-License-Identifier: Apache-2.0
"""Neutral Gaussian dilation and a curvature constraint on its source."""
import numpy as np
import collective as cm
from scipy.special import erfc
from base import box,tau50,_closed_shell

def modes(k,cut=35):
    n,r,u,L=box(k)
    v=np.array([(a,b) for a in range(cut+1) for b in range(-cut,cut+1) if a or b>0])
    q=np.sqrt(4*np.pi/n)*np.linalg.norm(v,axis=1)
    S0=np.ones(len(v))
    for count in (u,n-u):
        if count:
            m=_closed_shell(count,2*np.pi)
            occ=np.vstack([m,-m,[[0,0]]]).astype(int)
            a,c=np.unique((occ[None]-occ[:,None]).reshape(-1,2),axis=0,return_counts=True)
            z=np.zeros((2*cut+1,2*cut+1))
            z[tuple(a.T)]=c
            S0-=z[tuple(v.T)]/n
    return q,S0

def project(k):
    n,r,u,L=box(k)
    q,S0=modes(k)
    t=tau50*(r/50)**1.5
    P=1+r/20
    S,h,M,V,Q=cm.fields_q(q,r,S0)
    x=q*q/4
    H=-2*P*t/(r*q)*erfc(2*np.sqrt(t)*q/r)*np.exp(-x)
    w=1e6/n*(q/r)**2*S*H**2
    def price(f):
        return [np.average(f,weights=w),w@(f-1/3)**2,w@(f-np.average(f,weights=w))**2]
    return dict(neutral=price(x),flat=price(x*(1-x/3)),K=w.sum())

if __name__=='__main__':
    import inspect_shape as ds
    for name in ds.names:
        k=ds.mb.cases[name][1]
        d=project(k)
        print(name,np.round([*d['neutral'],*d['flat'],d['K']],3))
