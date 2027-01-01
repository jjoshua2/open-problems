# SPDX-License-Identifier: Apache-2.0
"""Independent direct runs. Arm assignment is frozen by batch."""
import argparse
import json
from pathlib import Path
import resource
from time import monotonic
import numpy as np
from check import keep
from endpoints import anchor_contrast
from live import bank_stats,settings as original
from live_shape import ids as before
from resume_shape import points
from mapstate import Mapped,OUT
from paths import read,sha,compact,eq
from sample import init,paths,measure,stat,checks,_motion

WORK=Path('work/map64')
ARMS={1:'transfer',2:'local',3:'transfer',4:'local'}


def ids():
    seen=before()
    for folder in ('shape33/batch1','shape33/batch2','pulse33/fresh'):
        files=list(Path(folder).glob('?1?*.json'))
        assert len(files)==8
        for path in files:
            keep(read(path),seen)
    for path in OUT.glob('batch?/?1?*.json'):
        keep(read(path),seen)
    return seen


def settings(s,j,test):
    c=original(s,j,test)
    seed=104860000+100*j+10*int(s.crystal)+s.tw+1000000*test
    c.update(arm=s.arm,seed=seed,shift=seed+300000 if s.crystal else None,
             leaps=7,step=.093 if s.crystal else .082)
    assert s.shared.train.isdisjoint([c['seed'],c['shift']])
    files=['shape33/'+k for k in ('mesh33.py','train_shape.py','screen_shape.py',
        'live_shape.py','resume_shape.py')]
    files+=['map64/'+k for k in ('targetfit.py','mapstate.py','screen64.py','screen64.json',
                                  'sample64.py','launch.sh','plan.md')]
    c['source'].update({f:sha(Path(f)) for f in files})
    return c


def one(j,p,t,test,seen):
    tick = monotonic()
    key = p+'1'+str(t)+('test' if test else '')
    dest = OUT/f'batch{j}'/(key+'.json')
    bank = WORK/f'batch{j}'/(key+'.npz')
    s = Mapped(p,t,ARMS[j])
    c = settings(s,j,test)
    a = read(OUT/'screen64.json')
    assert a['passed'][s.arm] and a['records'][f'{p}1{t}']['model']==s.digest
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
    arg.add_argument('batch',type=int,choices=tuple(ARMS))
    arg.add_argument('stage',choices=('test','sample'))
    args = arg.parse_args()
    seen = ids()
    for p,t in [('C',1),('G',0),('G',1),('C',0)]:
        one(args.batch,p,t,args.stage=='test',seen)
