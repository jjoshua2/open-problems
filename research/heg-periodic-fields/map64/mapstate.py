# SPDX-License-Identifier: Apache-2.0
"""Fixed 64-electron arms. Their only change beyond Core is a scalar field."""
import numpy as np
from live import Response
from crossfit import Values
from screen import change
from targetfit import Shared64,OUT,mesh,read,eq,sha,source


class Mapped(Response):
    def __init__(self,p,t,arm):
        assert arm in ('core','local','transfer')
        self.shared=Shared64(p,t) if arm=='core' else Mapped(p,t,'core')
        self.parent=self.shared.parent
        self.old=self.shared if arm=='core' else self.shared.old
        self.train=self.old.train
        self.arm,self.phase,self.crystal=arm,p,p=='C'
        self.combo=self.old.combo
        self.cheap=Values(self.combo)
        file=OUT/f'fit{p}.json'
        self.digest=sha(file)
        a=read(file)
        assert a['models']==self.old.models and a['phase']==p and a['tag']==mesh(64).tag
        assert not a['transfer']['absent']
        self.dw=np.array(a[arm]['w'],float)
        self.offset=a[arm]['offset']
        assert self.dw.shape==(len(self.combo.names),) and np.isfinite(self.dw).all()
        self.models=self.old.models+[self.digest]

    def fields(self,x,order):
        return sum(self.shared.fields(x,order)),change(self.combo,x,self.dw,self.offset)

    def logratio(self,x):
        O=self.cheap(x)
        full=self.old.logratio(x)+np.tanh(O@self.dw-self.offset)
        if self.arm!='core':
            full+=np.tanh(O@self.shared.dw-self.shared.offset)
        return full

    def check(self,x):
        a,b=self.fields(x,2)
        eq(a[:,0]+b[:,0],self.logratio(x),1.e-9)
        eq(a[:,0],self.shared.logratio(x),1.e-9)
        eq(b,change(self.combo,x+np.array([.639,-.27]),self.dw,self.offset),1.e-8)
        return float(abs(a[:,0]+b[:,0]-self.logratio(x)).max())


def rotate(s,x):
    other=Mapped(s.phase,1,s.arm)
    R=np.linalg.solve(s.L,np.array([[0,1],[-1,1]])@s.L)
    eq(R@R.T,np.eye(2))
    a=s.ev(x,2)
    b=other.ev(x@R,2)
    g=(a[:,5:].reshape(x.shape)@R).reshape(len(x),-1)
    diffs=[abs(a[:,0]-b[:,0]).max(),abs(s.kinetic(a)-other.kinetic(b)).max(),
           abs(a[:,4]-b[:,4]).max(),abs(g-b[:,5:]).max()]
    assert len(set(a[:,1]*b[:,1]))==1
    return dict(sign=(a[:,1]*b[:,1])[0],maxLogTVgrad=diffs)
