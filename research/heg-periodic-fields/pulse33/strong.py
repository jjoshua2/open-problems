# SPDX-License-Identifier: Apache-2.0
"""Frozen Shape under a stronger gradient guide, five-step propagation."""
import argparse
import json
import resource
from time import monotonic
from pathlib import Path
import numpy as np
import sample
import innerdirect
import inspect12

from prepare_strong import generated
from live_shape import Shape,ids,settings as original
from resume_shape import points
from paths import compact,sha,read,eq
from check import keep
from endpoints import anchor_contrast
from sample import paths,init,stat,checks,_motion,measure
from drift import audit,rows,influence,rhat,KEYS

OUT=Path('pulse33')
WORK=Path('work/pulse33')


def settings(s,test):
    c=original(s,1,test)
    seed=99140000+1000000*test+10*int(s.crystal)+s.tw
    c.update(step=.098 if s.crystal else .088,leaps=5,seed=seed,shift=seed+300000 if s.crystal else None,
             rep=3,guideDenominator=s.n,count=c['count'] if test else 16384)
    assert c['guide'] and s.shared.train.isdisjoint([seed,c['shift']])
    for name in ['pulse33/strong.py','pulse33/prepare_strong.py','pulse33/launch.sh','shape33/resume_shape.py']:
        c['source'][name]=sha(Path(name))
    modules=generated()
    for module in (sample,innerdirect,inspect12):
        path=Path(module.__file__).relative_to(Path.cwd())
        assert path.read_bytes()==modules[path]
        c['source'][str(path)]=sha(path)
    return c


def bank_stats(y,card):
    x=rows(y)
    g=influence(x)
    frac=(g*g).max((0,1))/(g*g).sum((0,1))
    block=dict(labels=KEYS,bank=card['bank'],chunks=x.reshape(8,32,512,9).sum(2),
               squared=frac,rhat=rhat(g),negative=np.count_nonzero(x[...,0]<0,axis=1))
    audit(block,card)
    return block


def explicit(s,x,y):
    # Bare gradient diagnostic, no dependency on the q function or guide denominator.
    z=s.parent.ev(x,1)
    expected=s.n/(s.n+(z[:,5:]**2).sum(1))
    eq(expected,y[:,8],1.e-8)
    if not s.crystal:
        eq(expected,y[:,0],1.e-8)
    return float(abs(expected-y[:,8]).max())


def one(p,t,test,seen):
    tick = monotonic()
    key = p+'1'+str(t)+('test' if test else '')
    dest = OUT/'fresh'/(key+'.json')
    bank = WORK/'fresh'/(key+'.npz')
    s = Shape(p,t)
    c = settings(s,test)
    a = read(Path('shape33')/'screen_shape.json')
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
    diagnostic = explicit(s,x[:,-1],y[:,-1])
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
    card = dict(**d,explicit=diagnostic,key=key,cfg=c,info=info,motion=motion,tests=tests,anchor=anchor,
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
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('test','sample'))
    arg=ap.parse_args()
    seen=ids()
    for f in Path('shape33').glob('batch?/?1?*.json'):
        keep(read(f),seen)
    for p,t in [('C',1),('G',1),('C',0),('G',0)]:
        if arg.stage=='sample':
            keep(read(OUT/'fresh'/f'{p}1{t}test.json'),seen)
        one(p,t,arg.stage=='test',seen)
