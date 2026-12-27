# SPDX-License-Identifier: Apache-2.0
"""Transport the fixed 128-Flex fluid correction to fresh paired trajectories."""
import argparse
import json
import resource
from pathlib import Path
import time
import numpy as np

from score import candidate, evaluate, energy, pool
from train import OUTPUT, register, sha, compact
from tail_summary import CELLS
from uncertainty import _motion


def run(label):
    slot=list(CELLS).index(label)
    n,model,digest=CELLS[label]
    assert sha(Path('day/data',model+'.json'))==digest
    data=Path('motion/data',f'tailpair_{label}.json')
    source=json.loads(data.read_bytes())
    assert source['modelSHA256']==digest and len(source['jobs'])==16 and not source['smokeOnly']
    pack=candidate('G',n)
    seen=set()
    for job in pack[3]['jobs']:
        register(job,seen)
    jobs={}
    for j in source['jobs']:
        start=time.monotonic()
        c=j['cfg']
        t,i=c['tw'],c['rep']
        assert (c['fit'],c['sha'],c['n'],c['rs'],c['burn'],c['count'])==(model,digest,n,31,4096,4096)
        direct=c.get('target')=='direct'
        arm='mobile' if direct else 'guide'
        seed=58000000+slot*10000+100*i+10*t+int(not direct)
        assert c['seed']==seed and i in range(4) and t in range(2)
        key=j['key']
        assert key==Path(key).name
        register(dict(ids=j['motion']['chainIDs'],streams=[seed]),seen)
        with np.load(Path('work/motion',key+'.npz'),allow_pickle=False) as f:
            x,y=f['x'],f['rows']
            assert json.loads(f['meta'].item())['cfg']==c
        assert _motion(x,key)==j['motion']
        assert x.shape==(12,4096,n,2) and x.dtype==y.dtype==np.float64
        assert y.shape==(12,4096,4 if direct else 7)
        expected=1. if direct else 1/(1+y[:,:,4])
        np.testing.assert_allclose(y[:,:,0],expected,rtol=1.e-13)
        z=evaluate(x,pack)
        seconds=time.monotonic()-start
        r=energy(y,z,seconds,False)
        np.testing.assert_allclose(r['stats']['E']['value'],j['values']['E'],atol=1.e-7,rtol=0.)
        np.testing.assert_allclose(r['stats']['B']['value'],j['values']['B'],atol=1.e-7,rtol=0.)
        jobs[arm,t,i]=dict(key=key,seed=seed,seconds=time.monotonic()-start,**r)
        print(key,seconds,r['stats']['gaincubic']['value'],flush=True)
    def group(a,ts,reps):
        return pool([jobs[a,t,i] for t in ts for i in reps])
    pooled={a:{'both':group(a,[0,1],range(4)),'10':group(a,[0],range(4)),
               '11':group(a,[1],range(4)),'first':group(a,[0,1],[0,1]),
               'second':group(a,[0,1],[2,3])} for a in ('mobile','guide')}
    compact(OUTPUT/f'change_{label}.json',dict(transfer=label,source=sha(data),fit=pack[-1],
            offset=pack[2],scale=n/128,model=digest,pooled=pooled,jobs=list(jobs.values()),
            seconds=sum(j['seconds'] for j in jobs.values()),
            peakKiB=resource.getrusage(0).ru_maxrss))
    print(label,[(k,v['both']['gaincubic']['value']) for k,v in pooled.items()])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('label',choices=list(CELLS))
    run(parser.parse_args().label)
