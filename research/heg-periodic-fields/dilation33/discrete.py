# SPDX-License-Identifier: Apache-2.0
"""Exact quadrature on a finite translation group, including a negative control."""
import argparse
from pathlib import Path
import numpy as np
from trial33 import OUT
from sample import sha,eq,compact,read
from dilate import mixed
import bridge

def test():
    # axes: trial, internal coordinate, translation in Z/3.
    A=np.array([[[2,-1,1],[1,1,2],[1,-2,-1]],
                [[1,2,-1],[1,-1,2],[-1,-2,2]]],float)
    F=1+np.arange(A.size).reshape(A.shape)%3
    F[1]=F[1,:,::-1]
    g=np.array([[2.,.5,.5],[1.,1.,1.]])
    eq(g.mean(1),1.)
    # Translation-invariant symmetric kinetic matrix with internal hopping.
    H=np.array([[3.,-1.,-2.],[-1.,2.,-1.],[-2.,-1.,3.]])
    V=np.array([-3.,2.,-1.])
    T=H@A+2*A-np.roll(A,1,2)-np.roll(A,-1,2)
    projected=A.mean(axis=2)
    norms=(projected**2).sum(1)
    refE=(projected*((H+np.diag(V))@projected.T).T).sum(1)/norms
    overlap=projected[0]@projected[1]/np.sqrt(norms.prod())
    # Compute every signed row. D is rational so replication under each
    # *different* guide gives the exact expectation without Monte Carlo.
    z=[]
    counts=[]
    for i,m,h in np.ndindex(3,3,3):
        l,r=(m-h)%3,(m+h)%3
        a=A[:,i]
        f=a*a*F[:,i]
        D=.65*g[:,h]*f[:,m]+.175*(f[:,l]+f[:,r])
        L,R=a[:,l]/np.sqrt(D),a[:,r]/np.sqrt(D)
        tl,tr=T[:,i,l]/a[:,l],T[:,i,r]/a[:,r]
        t=.5*(tl+tr)
        z.append(np.c_[np.log(D),L*R,t+V[i],t,t*0,np.sign(L),np.sign(R),L,R,tl,tr])
        counts.append(40*D)
    z=np.asarray(z)
    count=np.rint(counts).astype(int)
    eq(count,np.asarray(counts))
    paths=[np.repeat(z,n,axis=0)[None] for n in count.T]
    assert (z[:,:,1]<0).any() and (z[:,0,5]!=z[:,1,5]).any()
    point=mixed(paths)
    ref=np.array([overlap,0.,refE[0]-refE[1],refE[0]-refE[1]])
    eq(point,ref,1.e-11)
    direct=bridge.estimate([v[...,:7] for v in paths])
    eq(direct[:2],refE,1.e-11)
    eq(direct[-1],np.log(count[:,1].sum()/count[:,0].sum()),1.e-11)
    # Dropping the endpoint signs breaks both the energy and the kinetic null.
    wrong=[v.copy() for v in paths]
    for v in wrong:
        v[...,1]=abs(v[...,1])
        v[...,7:9]=abs(v[...,7:9])
    corrupted=mixed(wrong)
    assert min(abs(corrupted[1]),abs(corrupted[3]-ref[3]))>1.e-3
    return dict(energy=refE,rows=count.sum(0),observed=point,expected=ref,
                maxError=max(abs(point-ref)),lostSigns=corrupted,
                code={f:sha(Path(f)) for f in ('dilation33/discrete.py','dilation33/dilate.py','motion/bridge.py')})

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    d=test()
    print(d)
    f=OUT/'discrete.json'
    if a.save:
        compact(f,d)
    else:
        u=read(f)
        assert u['code']==d['code']
        for k in ('energy','rows','observed','expected','lostSigns'):
            eq(u[k],d[k],1.e-11)
