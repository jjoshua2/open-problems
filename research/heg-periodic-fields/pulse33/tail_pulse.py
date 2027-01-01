# SPDX-License-Identifier: Apache-2.0
"""Use the signed amplitude test with Response as the old state and Shape as new."""
from pathlib import Path
import argparse
import json
import time
import resource
import numpy as np

from live_shape import Shape
OUT=Path('pulse33')
from paths import read,eq,sha,compact
from bridge import shifts
from signed_response import probe

def run(root):
    tick = time.monotonic()
    data = {}
    for p in 'GC':
        for t in (0,1):
            name = f'{p}1{t}'
            s = Shape(p,t)
            card = OUT/'fresh'/(name+'.json')
            d = read(card)
            path = root/'strong'/'work'/card.with_suffix('.npz')
            assert d['cfg']['models']==s.models and sha(path)==d['bank']
            with np.load(path,allow_pickle=False) as z:
                assert json.loads(z['meta'].item())==d['cfg']
                X,y = z['x'],z['rows']
            if s.crystal:
                a,h = shifts(s.parent,8*16384,d['cfg']['shift'])
            where = {}
            for k,v in d['influence'].items():
                where.setdefault(tuple(v['index']),[]).append(k)
            samples = []
            for (i,b),why in sorted(where.items()):
                x = X[i,b][None]
                if s.crystal:
                    u = i*16384+b
                    x = x+(np.array([-1,1])[:,None,None]-a[u])*h[u]/2
                r = probe(s,x,y[i,b])
                samples.append(dict(index=[i,b],row=y[i,b],which=why,**r))
                print(name,i,b,why,[(a['h'],round(float(a['maximum']),7),a['passed'])
                                       for a in r['checks']],flush=True)
            data[name] = dict(card=sha(card),samples=samples)
    compact(OUT/'stencils.json',dict(data=data,source=sha(Path(__file__)),
        seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    a = ap.parse_args()
    run(a.base)
