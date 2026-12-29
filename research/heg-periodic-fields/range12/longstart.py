# SPDX-License-Identifier: Apache-2.0
"""Independent check of the 64 G twist-10 start difference. Keep separate."""
from pathlib import Path
import time
import resource
import json
import numpy as np

from target import Selected,stats
from innerdirect import settings,paths,measure
from paths import DIR,TMP,sha,compact,read,average,eq
from uncertainty import _motion
from ledger import reduce


def one(g):
    s=Selected(64,'G',0)
    cfg=settings(s,64,'G',0,0,g,False)
    seed=85000000+g
    cfg.update(seed=seed,burn=8192,window=sha(Path('range12/target.py')),program=sha(Path(__file__)))
    key=f'longstart{g}'
    path=DIR/(key+'.json')
    if path.exists():
        j=read(path)
        assert j['cfg']==cfg and j['bank']==sha(TMP/(key+'.npz'))
        return j
    tick=time.monotonic()
    x,info=paths(s,cfg)
    y,d=measure(s,cfg,x)
    y=np.concatenate([y,s.compare(x)],axis=2)
    out=stats(y,time.monotonic()-tick)
    eq(out['stats']['E']['value'],d['stats']['E']['value'])
    bank=TMP/(key+'.npz')
    np.savez(bank,x=x,rows=y,meta=json.dumps(cfg))
    rec=dict(**out,cfg=cfg,key=key,bank=sha(bank),point=d['maxPointError'],motion=_motion(x,key),
       info=info,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(path,rec)
    print(g,rec['stats']['E']['value'],rec['stats']['E']['start'],rec['flags'],flush=True)
    return rec


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    refs=read(DIR/'target64G10.json')
    rows=[one(g) for g in [0,1]]
    seen=set()
    for j in [refs]+rows:
        reduce(j)
        for k in j['motion']['chainIDs']+[j['cfg']['seed']]:
            assert k not in seen
            seen.add(k)
    z=average(rows)
    compact(DIR/'longstart.json',dict(original=refs['stats'],long=z,source=sha(DIR/'target64G10.json')))
    print('Long warm-up only',z['E']['value'],z['E']['start'])
