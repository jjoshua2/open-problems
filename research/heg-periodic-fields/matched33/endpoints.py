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
    assert np.prod([q[1] for q in z])==np.sign(w)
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
def anchor_contrast(s,x,y,c):
    # Two importance estimators for the same translation integral on the same rows.
    z,err=anchors(s,x,y,c)
    a=y.copy()
    a[:,:,0]=z[:,:,0]/z[:,:,2]
    m,n=x.shape[:2]
    def array(q):
        return rows(q).reshape(m,n//512,512,9).sum(2)
    def delta(k):
        # Matched chain deletions for differences of the two ratios.
        from drift import jack,se
        def part(u):
            if k=='mean':
                return jack(u)
            if k=='time':
                f,g=np.split(u,2,axis=1)
                v,b=jack(f)
                w,c=jack(g)
                return v-w,b-c
        v,b=part(array(a))
        w,d=part(array(y))
        return [v-w,se(b-d)]
    return dict(quantities=KEYS,maxReconstruction=err,mean=delta('mean'),time=delta('time'),
                startConditional=contrast(array(y),'start'),startSampled=contrast(array(a),'start'))
def run(base,j):
    data=OUT/f'batch{j}' if j else ROOT/'data'
    archive=base/f'batch{j}' if j else Path('.')
    dest=OUT/f'points{j}.json'
    assert not dest.exists()
    start=time.monotonic()
    checks={}
    for p,t in [('C',1),('C',0),('G',0),('G',1)]:
        k=key(p,t)
        r=read(data/(k+'.json'))
        targets={tuple(a['index']) for a in r['influence'].values() if a['squareShare']>.1}
        if k!='directC11' and not targets:
            continue
        c=r['cfg']
        s=CrystalHalf(t) if p=='C' else Shared(t)
        assert s.models==c['models'] and binary_hashes()==c['binary']
        bank=archive/'work/dilation33'/(k+'.npz')
        assert sha(bank)==r['bank']
        with np.load(bank,allow_pickle=False) as f:
            x,y=f['x'],f['rows']
        m,n=x.shape[:2]
        h=influence(rows(y))[:,:,KEYS.index('B')]
        pick=[]
        if k=='directC11':
            for start_at in (0,n//2):
                z=abs(h[:,start_at:start_at+n//2])
                i,l=np.unravel_index(z.argmax(),z.shape)
                pick.append([int(i),int(l+start_at)])
                targets.add((i,l+start_at))
        ab=shifts(s.parent,m*n,c['shift']) if s.crystal else None
        tests=[compare(s,x,y,i,l,ab) for i,l in sorted(targets)]
        print(j,k,[(v['index'],v['passed'],[e['maximum'] for e in v['errors']]) for v in tests],flush=True)
        controls=anchor_contrast(s,x,y,c) if k=='directC11' else None
        checks[k]=dict(bank=r['bank'],tests=tests,splitMax=pick,anchors=controls)
    write(dest,dict(checks=checks,script=sha(Path(__file__)),seconds=time.monotonic()-start,
                  peakKiB=resource.getrusage(0).ru_maxrss))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('batch',type=int,choices=range(4))
    args=ap.parse_args()
    run(args.base,args.batch)
