# SPDX-License-Identifier: Apache-2.0
"""C11 alone. Keep the tripled guide and restore the original integrator."""
import argparse
from pathlib import Path
import numpy as np
import strong as job
from paths import sha,read
from drift import rows,influence,rhat,KEYS,audit
from check import keep

HERE=Path('quarter33')
settings=job.settings


def config(s,test,j):
    c=settings(s,test)
    seed=112230011+100*j+1000000*test
    c.update(leaps=11,step=.078,seed=seed,shift=seed+300000,rep=3+j,
             count=256 if test else 12288)
    for f in ('plan.md','quarter.py','launch.sh'):
        c['source'][str(HERE/f)]=sha(HERE/f)
    assert s.shared.train.isdisjoint([seed,c['shift']])
    assert c['guideDenominator']==128 and c['burn']==(2048 if test else 8192)
    return c


def blocks(y,card):
    assert y.shape==(8,12288,10)
    x=rows(y)
    g=influence(x)
    frac=(g*g).max((0,1))/(g*g).sum((0,1))
    b=dict(labels=KEYS,bank=card['bank'],chunks=x.reshape(8,24,512,9).sum(2),
           squared=frac,rhat=rhat(g),negative=np.count_nonzero(x[...,0]<0,axis=1))
    audit(b,card)
    return b


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('j',type=int,choices=[1,2])
    ap.add_argument('stage',choices=['test','sample'])
    args=ap.parse_args()
    seen=job.ids()
    for d in ('shape33/batch1','shape33/batch2','pulse33/fresh',*[f'map64/batch{i}' for i in range(1,5)]):
        files=list(Path(d).glob('?1?*.json'))
        assert len(files)==8
        for f in files:
            keep(read(f),seen)
    job.OUT=HERE
    job.WORK=Path('work/quarter33')
    job.settings=lambda s,test:config(s,test,args.j)
    job.bank_stats=blocks
    if args.stage=='sample':
        keep(read(HERE/'fresh/C11test.json'),seen)
    job.one('C',1,args.stage=='test',seen)
