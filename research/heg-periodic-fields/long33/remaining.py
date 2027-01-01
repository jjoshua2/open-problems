# SPDX-License-Identifier: Apache-2.0
"""Preserve finished cards, replace only the per-point diagnostic in the pinned driver."""
from pathlib import Path
import sys
import numpy as np
import longer
from longer import ids,read,key,DATA,WORK,sha,keep
from signed import compare

original_cfg=longer.cfg
def corrected_cfg(s,j,test):
    c=original_cfg(s,j,test)
    c['source'].update({str(p):sha(p) for p in (DATA/'signed.py',DATA/'remaining.py',DATA/'remaining.sh')})
    return c

def run(j):
    seen=ids()
    for p,t in [('C',1),('G',1),('C',0),('G',0)]:
        h=key(p,t)+'test'
        r=read(DATA/f'batch{j}'/(h+'.json'))
        assert r['tests'] and r['cfg']['count']==(256 if p=='C' else 32)
        keep(r,seen)
    # longer.run takes both of these helpers from this module namespace.
    # All proposals, decisions, draws, estimators and old crystal checks are unchanged.
    longer.cfg=corrected_cfg
    longer.compare=compare
    for p,t in [('C',1),('G',1),('C',0),('G',0)]:
        if (j,p,t)==(1,'C',1):
            d=read(DATA/'batch1/directC11.json')
            assert d['cfg']['seed']==94680111
            assert sha(WORK/'batch1/directC11.npz')==d['bank']
            assert d['cfg']==original_cfg(longer.CrystalHalf(1),1,False)
            keep(d,seen)
            print('Preserved C11',d['bank'],flush=True)
            continue
        longer.run(j,p,t,False,seen)

def fixture():
    # Same many-body state on opposite sides of an odd permutation.
    from fresh128 import Shared
    from endpoints import compare as old
    s=Shared(1)
    with np.load('work/dilation33/fresh128G11.npz',allow_pickle=False) as f:
        x=f['x'][:1,:1].copy()
        y=f['rows'][:1,:1].copy()
    signs=[]
    historical=[]
    for i in range(2):
        z=compare(s,x,y,0,0,None)
        assert z['passed']
        signs.append(int(z['traces'][1][0]['sign']))
        try: old(s,x,y,0,0,None)
        except AssertionError: historical.append('rejected')
        else: historical.append('passed')
        bad=y.copy()
        bad[:,:,0]*=-1
        try: compare(s,x,bad,0,0,None)
        except AssertionError: pass
        else: raise AssertionError('Negative fluid weight accepted')
        x[:,:,[0,1]]=x[:,:,[1,0]]
    print('signs',signs,'old',historical,'corrected both pass, negative weights rejected')
    assert sorted(signs)==[-1,1]
    assert historical==['passed' if a==1 else 'rejected' for a in signs]

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    if sys.argv[1]=='fixture': fixture()
    else:
        assert sys.argv[1] in ('1','2')
        run(int(sys.argv[1]))
