# SPDX-License-Identifier: Apache-2.0
"""Additive signed group contributions, keeping both global denominators."""
import argparse
from pathlib import Path
import json
import numpy as np
from audit11 import OUT,read,sha,close,write,compare
from drift import rows,se

CENTER=-29220.
LABELS=['positive','negative','positiveHard','negativeHard']


def capture(file,card):
    r=read(card)
    assert sha(file)==r['bank']
    with np.load(file,allow_pickle=False) as f:
        assert json.loads(f['meta'].item())==r['cfg']
        y=f['rows']
    assert y.dtype==np.float64 and y.shape==(8,r['count'],10)
    close(rows(y).reshape(8,-1,512,9).sum(2),r['block']['chunks'])
    w,e,t,b,old,h,p,br,pin,q=y.transpose(2,0,1)
    v=w*np.exp(-2*h)
    parts=np.stack((w,v,w*(old-CENTER),v*(old-CENTER),w*p,w*b,
                    w*(e-CENTER),np.ones_like(e)),axis=-1)
    label=(w<0).astype(int)+2*(q>30)
    groups=np.stack([np.where((label==k)[:,:,None],parts,0.) for k in range(4)],axis=-2)
    sums=groups.reshape(8,4,-1,4,8).sum(2)
    return dict(card=str(card),sha=sha(card),sums=sums)


def component(u):
    a=u.sum(0)
    v=np.concatenate([a[None],a-u])
    W,V,H,L,P,B,E,N=np.moveaxis(v,-1,0)
    Z=W.sum(1,keepdims=True)
    D=V.sum(1,keepdims=True)
    assert Z.min()>0 and D.min()>0
    reweight=L/D-H/Z
    return dict(B=B/Z,energyOffset=E/Z,gainPrice=reweight-P/Z,price=P/Z,reweight=reweight,
                gain=L/D-E/Z,count=N/N.sum(1,keepdims=True),mass=W/Z)


def reduce(parts):
    def error(v):
        return np.sqrt(sum(se(z[1:])**2 for z in v))/len(v)
    def summarize(values):
        return np.array([np.mean([z[0] for z in values],axis=0),error(values)]).T
    def contrast(name):
        values=[]
        for r in parts:
            path=Path(r['card'])
            d=read(path)
            assert sha(path)==r['sha']
            u=np.array(r['sums'])
            if name=='mean':
                v=component(u.sum(1))
            else:
                a,b=[component(g.sum(1)) for g in np.split(u,2,axis=1)]
                v={k:q-b[k] for k,q in a.items()}
            for k in ('B','gainPrice','price','gain'):
                x=v[k].sum(1)
                close([x[0],se(x[1:])],d['stats'][k]['value' if name=='mean' else 'time'])
            values.append(v)
        result={}
        for k in values[0]:
            out={}
            for g,idx in [('total',[0,1,2,3]),('negative',[1,3]),('hard',[2,3]),('ordinary',[0])]:
                out[g]=summarize([v[k][:,idx].sum(1) for v in values])
            out['split']=summarize([v[k] for v in values])
            result[k]=out
        return result
    return {name:contrast(name) for name in ('mean','time')}


def run(args):
    path=OUT/f'parts{args.n}.json'
    if args.root:
        paths=[(f'shape{j}',f'shape33/batch{j}',f'shape33/batch{j}') for j in [1,2]]
        paths.append(('strong','pulse33/fresh','pulse33/fresh'))
        paths.extend((f'quarter{j}','quarter33/fresh',f'quarter33/batch{j}') for j in range(1,args.n+1))
        inputs=[capture(args.root/d/'work'/p/'C11.npz',Path(c)/'C11.json') for d,p,c in paths]
        write(path,dict(center=CENTER,labels=LABELS,inputs=inputs))
    z=read(path)
    a=z['inputs']
    assert z['center']==CENTER and z['labels']==LABELS and len(a)==3+args.n
    out={}
    for name,jobs in [('original',a[:2]),('strong',a[2:3]),('new',a[3:])]:
        out[name]=reduce(jobs)
        for k in ('gainPrice','B','price'):
            obs=out[name]['time'][k]
            print(name,k,*[np.round(obs[g],6) for g in ('total','ordinary','negative','hard')])
    dest=OUT/f'groups{args.n}.json'
    if args.root:
        write(dest,out)
    else:
        compare(out,read(dest))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('n',type=int,choices=(1,2))
    ap.add_argument('--root',type=Path)
    run(ap.parse_args())
