# SPDX-License-Identifier: Apache-2.0
"""Use the signed amplitude test with Response as the old state and Shape as new."""
from pathlib import Path
import argparse
import json
import time
import resource
import numpy as np

from live_shape import Shape
OUT=Path('quarter33')
from paths import read,eq,sha,compact
from bridge import shifts
from signed_response import probe

def run(root,j):
    tick = time.monotonic()
    data = {}
    for p in 'C':
        for t in (1,):
            name = f'{p}1{t}'
            s = Shape(p,t)
            card = OUT/f'batch{j}'/(name+'.json')
            d = read(card)
            path = root/f'quarter{j}'/'work'/OUT/'fresh'/'C11.npz'
            assert d['cfg']['models']==s.models and sha(path)==d['bank']
            with np.load(path,allow_pickle=False) as z:
                assert json.loads(z['meta'].item())==d['cfg']
                X,y = z['x'],z['rows']
            if s.crystal:
                a,h = shifts(s.parent,8*12288,d['cfg']['shift'])
            where = {}
            for k,v in d['influence'].items():
                where.setdefault(tuple(v['index']),[]).append(k)
            samples = []
            for (i,b),why in sorted(where.items()):
                x = X[i,b][None]
                if s.crystal:
                    u = i*12288+b
                    x = x+(np.array([-1,1])[:,None,None]-a[u])*h[u]/2
                r = probe(s,x,y[i,b])
                samples.append(dict(index=[i,b],row=y[i,b],which=why,**r))
                print(name,i,b,why,[(a['h'],round(float(a['maximum']),7),a['passed'])
                                       for a in r['checks']],flush=True)
            data[name] = dict(card=sha(card),samples=samples)
    compact(OUT/f'stencils{j}.json',dict(data=data,source=sha(Path(__file__)),
        seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('j',type=int,choices=(1,2))
    a = ap.parse_args()
    run(a.base,a.j)
