# SPDX-License-Identifier: Apache-2.0
"""Frozen Select coefficients and a separately fitted scalar correction at 33."""
from pathlib import Path
import numpy as np
from gas import Gas
from crystalguide import Crystal
from innerdirect import State
from wide import models
from windows import chosen
from windowfit import pack,CUTOFF
from full import transform,LIM
from paths import sha,read,eq,BASE

OUT=Path('dilation33/data')
WORK=Path('work/dilation33')
RS=33
RESCAP=.45

def binary_hashes():
    pairs=[s.split() for s in (WORK/'build.sha256').read_text().splitlines()]
    assert len(pairs)==10
    return {f:h for h,f in pairs}

def source_hashes():
    files=(*BASE,'range12/two.cpp','range12/coupled.py','range12/windowfit.py',
           'range12/paths.py','range12/inspect12.py','range12/confirm12.py','day/densities.py',
           'day/fourier.cpp','release/build.py','day/gasbuild.py','day/compile2.py','day/ceiling.py',
           'grid/order.py','grid/uncertainty.py','dilation33/trial33.py','dilation33/sample.py')
    return {p:sha(Path(p)) for p in files}

class Trial(State):
    """State.ev calls the parent once and dresses log, gradient and trace."""
    def __init__(self,n,p,t,arm='carry',rs=RS):
        assert (n in (64,128) and p in ('G','C') and t in (0,1)
                and arm in ('carry','local') and rs in (32,33))
        key=f'mx{p}{n}r{rs}Refit'
        digest=sha(Path('day/data',key+'.json'))
        assert digest==read(Path('motion/data',key+'.json'))['modelSHA256']
        self.crystal=p=='C'
        self.arm,self.phase=arm,p
        self.parent=(Crystal if self.crystal else Gas)(n,t,'polar' if self.crystal else 'gasP',key,rs=rs)
        assert (self.n,self.tw,self.rs)==(n,t,rs) and self.p[101]==t
        assert abs(self.K-5.e5/(n*rs**2))<1.e-12
        assert self.p[104]==1 and self.p[99]==n
        self.wide,v,c,_,_=models(p,n)
        choice,h=chosen()
        assert choice[p]=='s63low'
        self.basis,b,d,src=pack(n,p,63)
        self.models=[digest,sha(Path(f'flex24/data/wide{p}.json')),h,src]
        np.testing.assert_allclose(self.parent.L,self.basis.cell)
        assert self.basis.axes==v.shape[1]==597
        self.W=np.vstack((np.pad(v[-1],(0,len(b[0])-597)),b[0]))
        self.center=np.array([c[-1],d[0]])
        self.caps=np.array([LIM,CUTOFF])
        if arm=='local':
            assert rs==RS
            path=OUT/f'fit{n}{p}.json'
            m=read(path)
            assert [n,p,rs,self.models,RESCAP]==[m[k] for k in ('n','phase','rs','models','cap')]
            self.models.append(sha(path))
            self.W=np.vstack((self.W,np.asarray(m['fit']['w'])))
            self.center=np.r_[self.center,m['fit']['offset']]
            self.caps=np.r_[self.caps,RESCAP]
        self.W=np.ascontiguousarray(self.W)
        assert self.W.shape==(len(self.caps),2060) and np.isfinite(self.W).all()

    def logratio(self,x):
        u=self.basis(x)@self.W.T-self.center
        return (self.caps*np.tanh(u/self.caps)).sum(1)

    def layers(self,x,order):
        raw=self.basis(x,order,self.W)
        raw[:,:,0]-=self.center
        return [transform(raw[:,j],1.,cap) for j,cap in enumerate(self.caps)]

    def fields(self,x,order):
        j=self.layers(x,order)
        return sum(j[:-1]),j[-1]

    def check(self,x):
        # Compare the fused long-range block to a separate evaluator.
        raw=self.wide(x,2,self.W[:1,:597].copy())[:,0]
        raw[:,0]-=self.center[0]
        v=transform(raw,1.,LIM)
        z=self.layers(x,2)
        eq(v,z[0],2.e-7)
        eq(sum(z)[:,0],self.logratio(x))
        eq(sum(z)[:,2:].reshape(len(x),self.n,2).sum(1),0.)
        return float(abs(v-z[0]).max())
