# SPDX-License-Identifier: Apache-2.0
"""Directly check the interpolated energy estimator against recomputation using the original Ewald routine."""
from gaussian_multi import *
from tune_replay import vary
import json
def direct(s,alpha):
    z=block(data(s),slice(None,None,97))
    x,u,v,e,w,l=z
    for j in range(3):
        U,g,H,D=kernel(x,v)
        if j==0:
            b=-384*np.pi**2*alpha*g
            r=u+b
            delta=-(u*u+2*v*b).sum(1)
            l=l-4*alpha*U
        x=x+g.reshape(x.shape)
        A=H+np.eye(52)
        l+=np.linalg.slogdet(A)[1]
        delta-=np.trace(np.linalg.solve(A,D),axis1=1,axis2=2)
        r=np.linalg.solve(A,r[...,None])[...,0]
        v=(A@v[...,None])[...,0]
    E=e+1e6*((delta+(r*r).sum(1))/DEN+potential(x)-w)
    d=dict(np.load(root/f'gauss{s}.npz'))
    ref=vary(d,alpha).reshape(-1,2)[::97]
    error=abs(np.c_[l,E]-ref).max(0)
    assert error[0]<1e-11 and error[1]<1e-7
    return error.tolist()
if __name__=='__main__':
    alpha=json.loads((root/'tune.json').read_text())['scale']
    checks={s:direct(s,alpha) for s in new+archive}
    print(np.max(list(checks.values()),0))
    (root/'audit.json').write_text(json.dumps(checks,indent=2))
