# SPDX-License-Identifier: Apache-2.0
"""Signed per-endpoint stencils on the actual two states, including the gradient cross term."""
import argparse
import time
import resource
from pathlib import Path
import numpy as np
from check import OUT,ROOT,read,sha,write,key
from drift import rows,influence,close,KEYS,contrast
from freshC import CrystalHalf
from fresh128 import Shared
from trial33 import binary_hashes
from tails import derivative
from inspect12 import anchors
from bridge import shifts

def compare(s,x,y,i,j,ab):
    x0=x[i,j][None]
    w,e,t,b,old,du,price,br,_,_=y[i,j]
    if s.crystal:
        a,h=ab
        k=i*x.shape[1]+j
        mid=x0-a[k]*h[k]/2
        pts=[mid-h[k]/2,mid+h[k]/2]
    else:
        pts=[x0]
    z=[s.parent.ev(v,2)[0] for v in pts]
    assert z[0][1]*z[-1][1]==np.sign(w)
    v=s.parent.ev(x0,2)[0,4]
    close([q[4] for q in z],[v]*len(z))
    close(e-t,v)
    table=[]
    traces=[]
    for state in [s.prior,s]:
        # The last column of each stencil is the complete requested state.
        q=[derivative(state,p) for p in pts]
        table.append([a for a,_ in q])
        traces.append([seq for _,seq in q])
    errors=[]
    for l,h0 in enumerate((.002,.001,.0005)):
        g=np.array([[pair[l][0][:,-1] for pair in state] for state in traces])
        T=np.array([[pair[l][1][-1] for pair in state] for state in traces])
        target=np.array([[q['exact'][-1] for q in state] for state in table])
        gr=max(q['stencils'][l]['grad'][-1] for state in table for q in state)
        H=s.K*g[1,0]@g[1,-1]
        pr=s.K*((g[1]-g[0])**2).sum(1)
        d=T-target
        p=np.r_[T[0].mean()+v-old,T[1].mean()-t,H-(t-b),T[1].mean()-H-b,pr-price]
        errors.append(dict(h=h0,endpoint=d,grad=gr,raw=p,maximum=max(abs(d).max(),abs(p).max())))
    return dict(index=[int(i),int(j)],row=y[i,j],traces=table,errors=errors,
                passed=bool(errors[1]['maximum']<.03 and errors[1]['grad']<1e-5))
