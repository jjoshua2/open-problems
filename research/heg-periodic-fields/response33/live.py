# SPDX-License-Identifier: Apache-2.0
"""Fresh direct chains on the frozen bounded responses, old and new endpoint energies."""
import argparse
import json
from pathlib import Path
import resource
from time import monotonic
import numpy as np

from check import keep, prior
from crossfit import Values
from drift import audit, influence, KEYS, rhat, rows
from endpoints import anchor_contrast
from fit import CAP, OUT, state
from bridge import shifts
from innerdirect import State
from paths import read, sha, compact, eq
from sample import config, init, paths, measure, stat, checks, _motion
from screen import change, step

WORK = Path('work/response33')


class Response(State):
    """Continue to use the original undressed proposal force and guide."""
    def __init__(self,p,t):
        self.shared = state(p,t)
        self.crystal = self.shared.crystal
        self.phase = p
        self.arm = "densityResponse"
        self.parent = self.shared.parent
        self.dw,self.offset,_,self.digest = step(p)
        self.models = self.shared.models+[self.digest]
        self.cheap = Values(self.parent.basis)

    def logratio(self,x):
        d = self.cheap(x)@self.dw-self.offset
        return self.shared.logratio(x)+CAP*np.tanh(d/CAP)

    def fields(self,x,order):
        return (sum(self.shared.layers(x,order)),
                change(self.parent.basis,x,self.dw,self.offset))

    def check(self,x):
        a,b = self.fields(x,2)
        eq(a[:,0]+b[:,0],self.logratio(x),1.e-9)
        eq(a[:,0],self.shared.logratio(x),1.e-9)
        eq(b,change(self.parent.basis,x+np.array([.639,-.27]),self.dw,self.offset),1.e-8)
        return float(abs(a[:,0]+b[:,0]-self.logratio(x)).max())


def ids():
    seen = prior()
    for folder in ('matched33','long33'):
        for path in Path(folder).glob('batch?/*.json'):
            r = read(path)
            if 'cfg' in r:
                keep(r,seen)
    return seen


def settings(s,j,test):
    c = config(s,0,test)
    seed = 95160000+100*j+10*int(s.crystal)+s.tw+1000000*test
    c.update(arm='densityResponse',rep=j,seed=seed,step=.078 if s.crystal else .068,
        leaps=11,chains=8,shift=seed+300000 if s.crystal else None,
        count=(256 if s.crystal else 32) if test else 8192,
        burn=(2048 if s.crystal else 128) if test else 8192)
    assert s.shared.train.isdisjoint([c['seed'],c['shift']]) and c['guide']
    files = ('response33/live.py','response33/fit.py','response33/screen.py',
             'response33/launch.sh','response33/run.sh','guide31/values.cpp',
             'guide31/crossfit.py','dilation33/fresh128.py','dilation33/freshC.py',
             'dilation33/share33.py','matched33/drift.py','matched33/endpoints.py')
    c['source'].update({f:sha(Path(f)) for f in files})
    c['binary']['work/guide31/values.so'] = sha(Path('work/guide31/values.so'))
    return c


def bank_stats(y,card):
    x = rows(y)
    g = influence(x)
    frac = (g*g).max((0,1))/(g*g).sum((0,1))
    block = dict(labels=KEYS, bank=card['bank'], chunks=x.reshape(8,16,512,9).sum(2),
                 squared=frac, rhat=rhat(g), negative=np.count_nonzero(x[...,0]<0,axis=1))
    audit(block,card)
    return block


def points(s,X,y,c,d):
    # Compare both endpoints and both trials. Use complete wavefunctions here.
    if s.crystal:
        a,h = shifts(s.parent,X.shape[0]*X.shape[1],c['shift'])
    locations = {(i,X.shape[1]-1) for i in range(8)}
    locations.update(tuple(v['index']) for v in d['influence'].values())
    out = []
    for i,j in sorted(locations):
        x = X[i,j][None]
        w,e,t,b,old,du,price,br,_,_ = y[i,j]
        u = x
        if s.crystal:
            k = i*X.shape[1]+j
            u = x+(np.array([-1,1])[:,None,None]-a[k])*h[k]/2
        z = s.ev(u,2)
        prev = s.shared.ev(u,2)
        v = z[:,4].mean()
        assert z[0,1]*z[-1,1]==np.sign(w)
        eq(z[:,1],prev[:,1])
        eq(z[:,0]-prev[:,0],du)
        eq(z[:,4],e-t)
        eq(s.K*((z[:,5:]-prev[:,5:])**2).sum(1),price)
        g = s.K*z[0,5:]@z[-1,5:]
        diff = np.array([s.kinetic(prev).mean()+v-old,s.kinetic(z).mean()-t,g-t+b])
        eq(diff,0.,1.e-5)
        out.append(dict(index=[i,j],sign=z[:,1],errors=diff))
    return out


def one(j,p,t,test,seen):
    tick = monotonic()
    key = p+'1'+str(t)+('test' if test else '')
    dest = OUT/f'batch{j}'/(key+'.json')
    bank = WORK/f'batch{j}'/(key+'.npz')
    s = Response(p,t)
    c = settings(s,j,test)
    a = read(OUT/'screen.json')
    assert a['pass'][p] and a['records'][f'L1{p}1{t}']['model']==s.digest
    assert c['seed'] not in seen and c['shift'] not in seen
    assert not dest.exists() and not bank.exists()
    if not test:
        smoke = read(dest.with_name(p+'1'+str(t)+'test.json'))
        assert smoke['tests']['symmetry']<1.e-6 and smoke['cfg']['models']==s.models
    init(s,c)
    print(key,'start',c['seed'],flush=True)
    x,info = paths(s,c)
    sample = monotonic()-tick
    print(key,'sampled',x.shape,round(sample,1),flush=True)
    y,base = measure(s,c,x)
    measured = monotonic()-tick-sample
    if test:
        from inspect12 import anchors
        anchor = dict(maxReconstruction=anchors(s,x,y,c)[1])
    else:
        anchor = anchor_contrast(s,x,y,c)
    d = stat(y,monotonic()-tick)
    for name,row in base['stats'].items():
        eq(d['stats'][{'check':'weak0','Wide':'baseline'}.get(name,name)]['value'],row['value'])
    motion = _motion(x,key)
    tests = checks(s,x[1:2,-1]) if test else None
    point = points(s,x,y,c,d)
    if not test:
        tmp = bank.with_suffix('.partial')
        with tmp.open('xb') as f:
            np.savez(f,x=x,rows=y,meta=json.dumps(c))
        tmp.replace(bank)
    card = dict(**d,key=key,cfg=c,info=info,motion=motion,tests=tests,anchor=anchor,
        bank=None if test else sha(bank),point=point,independent=base['maxPointError'],
        sampleSeconds=sample,evalSeconds=measured,seconds=monotonic()-tick,
        peakKiB=resource.getrusage(0).ru_maxrss)
    keep(card,seen)
    if not test:
        card['block'] = bank_stats(y,card)
    compact(dest,card)
    print(key,'done',round(card['seconds'],2),*[card['stats'][k]['value'] for k in
          ('E','B','gain','gainPrice')],card['flags'],flush=True)


if __name__=='__main__':
    arg = argparse.ArgumentParser()
    arg.add_argument('batch',type=int,choices=(1,2))
    arg.add_argument('stage',choices=('test','sample'))
    args = arg.parse_args()
    seen = ids()
    for p,t in [('C',1),('G',0),('G',1),('C',0)]:
        one(args.batch,p,t,args.stage=='test',seen)
