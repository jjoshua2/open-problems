# SPDX-License-Identifier: Apache-2.0
"""Check the score term from signed amplitudes along the shape gradient."""
import argparse
import json
from pathlib import Path
import resource
from time import monotonic
import numpy as np
from paths import read,sha,eq,compact
from live_shape import Shape
from bridge import shifts
from screen import change

OUT=Path('quarter33')


def probe(s,X,y,d):
    a,h=shifts(s.parent,y.shape[0]*y.shape[1],d['cfg']['shift'])
    hi={tuple(v['index']) for v in d['influence'].values()}
    n=y.shape[1]
    assert n%64==0
    regular={(i,j) for i in range(8) for j in range(n//128,n,n//64)}
    loc=np.array(sorted(hi|regular))
    i,j=loc.T
    k=i*n+j
    x=X[i,j]
    w,e,_,_,old,H,price,_,_,_=y[i,j].T
    U=change(s.combined,x,s.dw,s.offset)
    eq(H,U[:,0],1.e-10)
    g=U[:,2:]
    norm=np.linalg.norm(g,axis=1)
    assert min(norm)>0
    eq(price,s.K*norm**2,1.e-10)
    pos=x[:,None]+(np.array([-1.,1.])[None,:]-a[k,None])[:,:,None,None]*h[k,None,None]/2
    direction=(g/norm[:,None]).reshape(len(k),1,128,2)
    def signed(v):
        z=np.ascontiguousarray(v.reshape(-1,128,2))
        base=np.vstack([s.parent.ev(z[b:b+128])[:,:2] for b in range(0,len(z),128)])
        base[:,0]+=s.logratio(z)
        return base.reshape(len(k),2,2).transpose(2,0,1)
    u,v=signed(pos)
    assert np.all(v.prod(1)==np.sign(w))
    target=old+price-e-s.K*U[:,1]
    total=y[:,:,0].sum()
    out=[]
    for step in (.002,.001):
        def relative(mult):
            q,p=signed(pos+mult*step*direction)
            return p*v*np.exp(q-u)
        r,b,c,f=[relative(m) for m in (-2.,-1.,1.,2.)]
        deriv=((r-8*b+8*c-f)/(12*step)).sum(1)
        approx=s.K*norm*deriv
        err=abs(approx-target)
        ids=np.argsort(-err)[:4]
        weighted=abs(err*w/total)
        out.append(dict(step=step,maxError=err.max(),rms=np.sqrt(np.mean(err**2)),
                        maxWeighted=weighted.max(),maxRelative=(err/(1+abs(target))).max(),
                        at=loc[ids],direct=target[ids],stencil=approx[ids],
                        oppositeSigns=sum(int((z<0).sum()) for z in (r,b,c,f))))
    return dict(maxima=sorted(hi),count=len(loc),regular=len(regular),stencils=out)


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('root',type=Path)
    args=arg.parse_args()
    tick=monotonic()
    s=Shape('C',1)
    paths=['shape1/work/shape33/batch1','shape2/work/shape33/batch2','strong/work/pulse33/fresh',
           'quarter1/work/quarter33/fresh','quarter2/work/quarter33/fresh']
    inputs=read(OUT/'parts2.json')['inputs']
    checks=[]
    for name,z in zip(paths,inputs):
        d=read(z['card'])
        f=args.root/name/'C11.npz'
        assert d['bank']==sha(f) and s.models==d['cfg']['models']
        with np.load(f,allow_pickle=False) as file:
            assert json.loads(file['meta'].item())==d['cfg']
            a=probe(s,file['x'],file['rows'],d)
        a.update(digest=z['sha'],card=z['card'])
        print(name,a['count'],a['stencils'][1]['maxError'],round(monotonic()-tick,2),flush=True)
        checks.append(a)
    compact(OUT/'axis.json',dict(checks=checks,source=sha(Path(__file__)),seconds=monotonic()-tick,
            peakKiB=resource.getrusage(0).ru_maxrss))
