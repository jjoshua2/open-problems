# SPDX-License-Identifier: Apache-2.0
"""Measure the off-star step relative to Response using the same bare guide."""
import argparse
import json
from pathlib import Path
import resource
from time import monotonic
import numpy as np

from check import keep
from endpoints import anchor_contrast
from live import Response, points, bank_stats, ids as before, settings as original
from crossfit import Values
from paths import read,sha,compact,eq
from sample import init,paths,measure,stat,checks,_motion
from screen_shape import params,change,inputs,OUT,OLD

WORK = Path('work/shape33')


class Shape(Response):
    def __init__(self,p,t):
        self.shared = Response(p,t)
        self.shared.train = self.shared.shared.train
        self.parent = self.shared.parent
        self.arm,self.phase,self.crystal = 'shape',p,self.shared.crystal
        _,self.combined = inputs(p)
        self.dw,self.offset,self.digest = params(p)
        self.models = self.shared.models+[self.digest]
        self.cheap = Values(self.combined)

    def fields(self,x,order):
        return (sum(self.shared.fields(x,order)),
                change(self.combined,x,self.dw,self.offset))

    def check(self,x):
        a,b = self.fields(x,2)
        eq(a[:,0]+b[:,0],self.logratio(x),1.e-9)
        eq(a[:,0],self.shared.logratio(x),1.e-9)
        eq(b,change(self.combined,x+np.array([.639,-.27]),self.dw,self.offset),1.e-8)
        return float(abs(a[:,0]+b[:,0]-self.logratio(x)).max())


def ids():
    seen=before()
    for path in OLD.glob('batch?/?1?*.json'):
        keep(read(path),seen)
    return seen


def settings(s,j,test):
    c=original(s,j,test)
    seed=96810000+100*j+10*int(s.crystal)+s.tw+1000000*test
    c.update(arm='shape',seed=seed,shift=seed+300000 if s.crystal else None)
    assert s.shared.train.isdisjoint([c['seed'],c['shift']])
    files=['shape33/'+k for k in ('mesh33.py','train_shape.py','screen_shape.py',
        'live_shape.py','launch.sh','geometry.json','screen_shape.json')]
    c['source'].update({f:sha(Path(f)) for f in files})
    return c


def one(j,p,t,test,seen):
    tick = monotonic()
    key = p+'1'+str(t)+('test' if test else '')
    dest = OUT/f'batch{j}'/(key+'.json')
    bank = WORK/f'batch{j}'/(key+'.npz')
    s = Shape(p,t)
    c = settings(s,j,test)
    a = read(OUT/'screen_shape.json')
    assert a['passed'][p] and a['records'][f'1{p}1{t}']['model']==s.digest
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
        if not read(OUT/'screen_shape.json')['passed'][p]:
            continue
        if args.stage=='sample':
            keep(read(OUT/f'batch{args.batch}'/f'{p}1{t}test.json'),seen)
        one(args.batch,p,t,args.stage=='test',seen)
