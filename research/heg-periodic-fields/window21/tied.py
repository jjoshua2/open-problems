# SPDX-License-Identifier: Apache-2.0
"""Constrain the extra short spline inside ALL contractions of the trainable state.

The full 7/5-dimensional radial tensors are stored. The model at scoring
time stays exactly the original. Training sees only their independent axes.
"""
from pathlib import Path
import hashlib
import numpy as np


class Tie:
    def __init__(self,e,p):
        assert e.n==e.nup==21 and p['first']==0 and all(not p[f'D{r}'].size for r in range(e.rounds))
        idx=np.arange(e.size)
        factor=np.ones(e.size)
        for s in range(e.rounds):
            def ids(k):
                return np.arange(e.size)[e.where[k+str(s)]].reshape(p[k+str(s)].shape)
            row=ids('e')
            idx[row[0]]=row[1]
            factor[row[0]]=-.5
            for k in 'EBCAL':
                row=ids(k)
                assert row.shape==(5 if k=='B' else 7,7)
                for ij in np.ndindex(row.shape):
                    idx[row[ij]]=row[tuple(max(1,h) for h in ij)]
                    factor[row[ij]]=(-.5)**ij.count(0)
            for k in 'HVW':
                row=ids(k)
                r=5 if k=='W' else 7
                pairs=list(zip(*np.triu_indices(r)))
                assert len(pairs)==len(row)
                for i,ij in enumerate(pairs):
                    idx[row[i]]=row[pairs.index(tuple(max(1,h) for h in ij))]
                    # The diagonal (1,1) expands with a factor 2 at (0,1).
                    factor[row[i]]=(-.5)**ij.count(0)*(2 if ij==(0,1) else 1)
        self.dst=np.flatnonzero(factor!=1)
        self.src=idx[self.dst]
        self.rev=np.flatnonzero(factor==1)
        self.f=factor[self.dst]
        assert not set(self.src).intersection(self.dst)
        v=e.flat(p)
        assert np.all(v[self.dst]==0.) and np.all(v[self.src]==0.)

    def constrain(self,v):
        v[self.dst]=v[self.src]*self.f
        return v

    def backward(self,o):
        # Several hidden entries can contribute to the same retained one.
        for i,j,c in zip(self.dst,self.src,self.f):
            o[:,j]+=c*o[:,i]
        o[:,self.dst]=0
        return o


def check(e,p,pts):
    w=Tie(e,p)
    v=e.flat(p)
    rng=np.random.default_rng(20261229)
    d=np.zeros_like(v)
    d[w.src]=rng.normal(size=len(w.src))
    d=w.constrain(d)
    h=1.e-6
    x=pts[:24]
    y=e.run(p,x,2)[3]
    slope=y@d
    test=w.backward(y.copy())@d
    np.testing.assert_allclose(test,slope,atol=1.e-8)
    l,r=[e.run(e.unflat(v+b*h*d,p),x)[0] for b in (-1,1)]
    delta=abs((r-l)/(2*h)-slope)
    np.testing.assert_allclose(delta,0.,atol=1.e-5)
    return dict(tied=len(w.dst),kept=e.size-len(w.dst),pullback=abs(test-slope).max(),
                fd=delta.max())


def patch(script,out):
    b=Path(script).read_bytes()
    assert hashlib.sha256(b).hexdigest()=='6282a074413c4f62ab33d80594fe312d2fa9f757de50c29117f8078762b6a314'
    text=b.decode()
    anchor='    P = len(free)'
    inserts={
      anchor:'''    from tied import Tie
    ties=Tie(E,p)
    free=np.intersect1d(free,ties.rev)
    original_run=E.run
    def run_projected(p,x,level=0):
        z=original_run(p,x,level)
        if level==2:
            ties.backward(z[3])
        return z
    E.run=run_projected
    P = len(free)''',
      '        v[free] += lr * q':'        v[free] += lr * q\n        ties.constrain(v)'}
    for k,v in inserts.items():
        assert text.count(k)==1
        text=text.replace(k,v)
    with Path(out).open('x') as f:
        f.write(text)
