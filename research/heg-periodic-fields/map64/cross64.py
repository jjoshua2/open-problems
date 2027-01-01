# SPDX-License-Identifier: Apache-2.0
"""Two-sided common-node ratios and point checks on each direct bank separately."""
from pathlib import Path
import argparse
import json
import resource
import time
import numpy as np
from sample64 import OUT,ARMS,Mapped
from screen64 import differences
from stats31 import summarize,ratio_rows
from screen import change
from paths import compact,read,sha,eq
from signed_response import probe,shifts


def tails(s,X,y,d):
    if s.crystal:
        a,h=shifts(s.parent,y.shape[0]*y.shape[1],d['cfg']['shift'])
    where={}
    for label,v in d['influence'].items():
        where.setdefault(tuple(v['index']),[]).append(label)
    out=[]
    for (i,b),why in sorted(where.items()):
        x=X[i,b][None]
        if s.crystal:
            u=i*y.shape[1]+b
            x=x+(np.array([-1,1])[:,None,None]-a[u])*h[u]/2
        r=probe(s,x,y[i,b])
        out.append(dict(index=[i,b],row=y[i,b],which=why,**r))
        if not r['checks'][1]['passed']:
            print('strict miss',s.phase,s.tw,(i,b),why,r['checks'][1])
    return out


def one(base,j,p,t):
    name=p+'1'+str(t)
    tick=time.monotonic()
    cards=OUT/f'batch{j}'
    card=cards/(name+'.json')
    d=read(card)
    path=base/f'target{j}'/'work'/card.with_suffix('.npz')
    assert sha(path)==d['bank']
    with np.load(path,allow_pickle=False) as z:
        assert json.loads(z['meta'].item())==d['cfg']
        X,y=z['x'],z['rows']
    assert X.shape==(8,8192,64,2) and y.shape==(8,8192,10)
    assert X.dtype==y.dtype==np.float64 and np.isfinite(y).all() and np.isfinite(X).all()
    arms=['transfer','local']
    states=[Mapped(p,t,a) for a in arms]
    s=states[arms.index(ARMS[j])]
    assert s.models==d['cfg']['models'] and s.arm==d['cfg']['arm']
    terms=[]
    for x in X:
        A,B=[change(u.combo,x,u.dw,u.offset) for u in states]
        z=np.stack([np.c_[q[:,0],s.K*(q[:,2:]**2).sum(1)] for q in (A,B,(A+B)*.5)],axis=1)
        terms.append(z)
    z=np.array(terms)
    eq(z[:,:,arms.index(s.arm)],y[:,:,5:7],1.e-9)
    w,e,_,_,old,F,price,br,_,_=y.transpose(2,0,1)
    c=w*np.exp(-2*F)
    obs=dict(core=ratio_rows(old,c),coreBragg=ratio_rows(br,c))
    for l,k in enumerate(arms+['mid']):
        v=c*np.exp(2*z[:,:,l,0])
        obs[k]=ratio_rows(old+z[:,:,l,1],v)
        obs[k+'Bragg']=ratio_rows(br,v)
    forms=differences(obs)
    forms.update(gainMid=dict(core=1,mid=-1),overTransfer=dict(transfer=1,mid=-1),
                 overLocal=dict(local=1,mid=-1),
                 bend=dict(transfer=.5,local=.5,mid=-1))
    for k in arms+['mid']:
        forms[k+'Order']={k+'Bragg':1,'coreBragg':-1}
    r=summarize(obs,forms)
    for i,k in [('core','baseline'),(s.arm,'priceForm'),('gain'+s.arm.title(),'gainPrice')]:
        eq(r['stats'][i]['value'],d['stats'][k]['value'])
    r.update(card=sha(card),arm=s.arm,tails=tails(s,X,y,d),seconds=time.monotonic()-tick,
             peakKiB=resource.getrusage(0).ru_maxrss)
    print(j,name,round(r['seconds'],1),*[r['stats'][k]['value'] for k in
            ('gainTransfer','gainLocal','advantage','gainMid')],flush=True)
    return r


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('j',type=int,choices=tuple(ARMS))
    a=ap.parse_args()
    rec={p+'1'+str(t):one(a.base,a.j,p,t) for p in 'GC' for t in (0,1)}
    compact(OUT/f'cross{a.j}.json',dict(records=rec,source=sha(Path(__file__))))
