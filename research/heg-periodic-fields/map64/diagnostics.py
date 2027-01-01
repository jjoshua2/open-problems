# SPDX-License-Identifier: Apache-2.0
"""Find diagnostics from complete direct and cross cards, without private banks."""
import json
from pathlib import Path

def read(p):
    return json.loads(p.read_bytes())

root=Path('map64')
def span(v):
    v=list(v)
    return [min(v),max(v)]

if __name__=='__main__':
    for j in range(1,5):
        cross=read(root/f'cross{j}.json')['records']
        for name,rec in cross.items():
            r=read(root/f'batch{j}'/(name+'.json'))
            print(j,name,'flags',r['flags'],'B, E and gainPrice early-late',
                  *[r['stats'][k]['time'] for k in ('B','E','gainPrice')])
    rows=[read(f) for f in sorted(root.glob('batch?/?1?.json'))]
    probes=[s for f in sorted(root.glob('cross?.json')) for r in read(f)['records'].values() for s in r['tails']]
    print('strict misses',[(v['index'],v['checks'][1]) for v in probes if not v['checks'][1]['passed']])
    for p in 'GC':
        active=[r for r in rows if r['cfg']['phase']==p]
        print(p,'observation count',sum(r['count']*r['chains'] for r in active))
        for k in ('ESS','sign','maxRelative'):
            print(k,span(r['weights']['E'][k] for r in active))
        for k in ('tau','influenceVariance','ESSperSecond'):
            print(k,span(r['stats']['E'][k] for r in active))
        print('max energy Rhat',max(r['splitRhat']['E'] for r in active),
              'max row shares',[(k,max(r['influence'][k]['squareShare'] for r in active)) for k in ('E','B','gain','gainPrice')])
        print('max reconstruction',max(r['anchor']['maxReconstruction'] for r in active))
    print('largest peakKiB',max(r['peakKiB'] for r in rows))
    print('direct seconds',sum(r['seconds'] for r in rows))
