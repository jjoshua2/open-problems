# SPDX-License-Identifier: Apache-2.0
"""Read the compact direct and bridge cards with matching block duration."""
import argparse
from math import hypot,isclose
import json
from pathlib import Path

D=Path('dilation33/data')

def read(name):
    return json.loads((D/(name+'.json')).read_bytes())

def run():
    answer={}
    for n,d in read('twist').items():
        panel=read('study')[n]['local']['panels']
        orig,bridge=d['direct'],d['pooled']['gain']
        sources=[panel[t]['G']['E'] for t in ('11','10')]
        for p in ('G','C','gap'):
            a,b=[panel[t][p]['E']['value'] for t in ('11','10')]
            assert isclose(a[0]-b[0],orig[p][0],abs_tol=1.e-8)
            assert isclose(hypot(a[1],b[1]),orig[p][1])
        a,b=sources
        pooled=[orig['G'][0]-bridge['value'][0],hypot(orig['G'][1],bridge['value'][1])]
        assert all(isclose(x,y) for x,y in zip(pooled,d['GminusPairedC']))
        # C uses every other step. Compare durations in *raw* cycles.
        w={str(2*int(k)):e for k,e in bridge['blocks'].items()}
        assert a['blocks'].keys()==b['blocks'].keys()==w.keys()
        joint={k:hypot(e,a['blocks'][k],b['blocks'][k]) for k,e in w.items()}
        free=read('twistControls')['orbit'][n]['free']
        assert [x['twist'] for x in free]==[10,11]
        free_delta={k:free[1][k]-free[0][k] for k in ('freeT','freeX','freeWithoutSelf')}
        out=dict(free=free_delta,fluid=orig['G'],crystal=bridge['value'],rawGap=orig['gap'],
                 pairedGap=pooled,jointSE=joint,maxBlockSE=max(joint.values()))
        answer[n]=out
        print(n,out)
    return answer

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    x=run()
    if a.save:
        with (D/'twistGap.json').open('x') as f:
            json.dump(x,f,allow_nan=False,indent=1)
            f.write('\n')
    else:
        assert read('twistGap')==x
