# SPDX-License-Identifier: Apache-2.0
"""Check the largest raw local energy against signed, unnormalized differences."""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from bridge import shifts,log_gaussian
from bounded import MASS
from full import C,N,check,state
from train import OUTPUT,WORK,compact,sha
from umbrella import q
from wide import models
from widerun import Wave
from at32 import state as state32


def test(card):
    start=time.monotonic()
    d=json.loads(card.read_bytes())
    cfg=d['cfg']
    p,t=cfg['phase'],cfg['tw']
    f=(Wave(state(p,t)[0],models(p)) if cfg['rs']==31 else state32(p,t)[0])
    with np.load(WORK/(card.stem+'.npz'),allow_pickle=False) as data:
        assert json.loads(data['meta'].item())==cfg
        x,y=data['x'],data['rows']
    w,e=y[:,:,0],y[:,:,1]
    T=y[:,:,2]
    E=np.average(e,weights=w)
    influence=w*(e-E)/w.mean()
    assert abs(influence.var()-d['stats']['E']['influenceVariance'])<1.e-5
    np.testing.assert_allclose(e.var(),d['proposalEnergyVariance'])
    i,j=map(int,np.unravel_index(np.argmax(abs(e)),e.shape))
    row=i*e.shape[1]+j
    z=x[i,j:j+1]
    idx=np.arange(len(x))!=i
    W=w[i,j]
    delete=(E-e[i,j])*W/(w.sum()-W)
    whole=np.average(e[idx],weights=w[idx])-E
    assert p=='C'
    a,h=shifts(f.parent,w.size,cfg['shift'])
    half=h[row:row+1,None,:]/2
    mid=z-a[row]*half
    points=np.vstack((mid,mid-half,mid+half))
    old=f.parent.ev(points,1)
    actual=f.ev(points,1)
    L=actual[:,0]
    signs=actual[:,1]
    guide=1+q(old)/C if cfg['guide'] else np.ones(3)
    den=np.logaddexp.reduce(2*L+np.log(guide)+
        np.r_[np.log(MASS)+log_gaussian(f.parent,h[row:row+1]),np.log([(1-MASS)/2]*2)])
    raw=signs[1]*signs[2]*np.exp(L[1]+L[2]-den)
    check(raw,W,1.e-7)
    np.testing.assert_allclose(raw*f.kinetic(actual[1:]).mean(),W*T[i,j],rtol=2.e-5,atol=1.e-7)
    # Hold the mixture denominator fixed. Cross a zero without dividing by
    # that endpoint's amplitude. Displace one endpoint at a time.
    def fd(step):
        pieces=[]
        changes=[]
        for side in [1,2]:
            base=points[side:side+1]
            delta=step*np.eye(2*N).reshape(-1,N,2)
            b=base+np.vstack([k*delta for k in (-2,-1,1,2)])
            u=np.vstack([f.parent.ev(part) for part in np.array_split(b,8)])
            signs4=u[:,1]*signs[3-side]
            vals=signs4*np.exp(u[:,0]+f.logratio(b)+L[3-side]-den)
            l,m,r,s=vals.reshape(4,-1)
            changes.append(int((u[:,1]!=signs[side]).sum()))
            pieces.append(-f.K*(-l+16*m-30*raw+16*r-s).sum()/(12*step*step))
        target=float(np.mean(pieces))
        error=target-W*T[i,j]
        return dict(step=step,weightedT=target,error=error,changes=changes,
                    impact=error/w.sum())
    tests=[fd(v) for v in (.001,.0005)]
    assert max(abs(s['impact']) for s in tests)<1.e-5,tests
    result=dict(source=sha(card),job=card.stem,chain=i,draw=j,seed=cfg['shift'],anchor=int(a[row]),
        logEndpoints=L,phase=signs,guide=guide,denLog=den,W=W,E=e[i,j],T=T[i,j],weightedT=W*T[i,j],
        proposalVariance=e.var(),influenceVariance=influence.var(),influence=influence[i,j],
        maxInfluence=np.max(abs(influence)),deleteRowChange=delete,deleteChainChange=whole,
        samples=w.size,stencils=tests,seconds=time.monotonic()-start)
    print(card.stem,i,j,e[i,j],W,delete,tests,flush=True)
    return result


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('rs',type=int,choices=(31,32))
    cli.add_argument('reps',type=int,nargs='+')
    args=cli.parse_args()
    prefix='wideC' if args.rs==31 else 'rs32C'
    sites=[OUTPUT/f'{prefix}{i}1{t}.json' for i in args.reps for t in (0,1)]
    key=max(sites,key=lambda p:json.loads(p.read_bytes())['proposalEnergyVariance'])
    compact(OUTPUT/('extreme'+str(args.rs)+'_'+''.join(map(str,args.reps))+'.json'),test(key))
