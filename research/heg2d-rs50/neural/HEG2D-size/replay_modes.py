# SPDX-License-Identifier: Apache-2.0
"""Recompute both locked trials, including failed forecasts, from saved draws and polynomials."""
import projected as pj, mode_bank as mb, predict25 as ft, corner_change as cc
import challenge, compare_modes, exponent, state25
from replay import read,same as leaf
import numpy as np

def same(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:same(a[k],b[k])
    elif isinstance(a,(tuple,list)) and len(a) and isinstance(a[0],dict):
        for x,y in zip(a,b,strict=True):same(x,y)
    else:leaf(a,b)

def replay():
    for name,k in ft.tests.items():
        inst,p=state25.generate(int(k.split('_')[0]))
        same(inst,read('instances/'+k))
        same(p,dict(np.load(ft.file(k))))
        same(pj.forecast(name),read('predicted25')[name])
    for name in pj.allrows:
        mb.check(name)
        same(pj.process(name),read('projected/'+name))
    for name in pj.converted+pj.controls:
        same(pj.alternatives(name),read('closures')[name])
    same({name:cc.assess(name) for name in cc.names},read('cost_changes'))
    same(exponent.verify(),read('exponent'))
    same(compare_modes.study(),read('mode_comparison'))
    import oscillator_check
    for key in cc.names+[challenge.name]:oscillator_check.verify(key)
    # study activates the 12-density experiment last, in its own folder.
    same(challenge.forecast(),read('forecast12'))
    inst,p,_=ft.trial(challenge.k)
    same(inst,read('instances/'+challenge.k))
    same(p,dict(np.load(ft.file(challenge.k))))
    mb.check(challenge.name)
    same(pj.process(challenge.name),read('projected/'+challenge.name))
    same(cc.assess(challenge.name),read('changes12'))
    for key in ['projection_checks','state25_checks','extra_checks','opposite_checks','patch25_checks','adapter25']:
        for rec in read(key).values():
            assert max(rec.get('stress',{'none':-1}).values())<0
            assert all(abs(v)<1.e-6 for k,v in rec.items() if k!='stress')
    for rec in read('contact25').values():
        for label in ['original','patched']:
            b=rec[label]
            ref=np.asarray(rec['prediction']) if label=='original' else 0
            same(np.max(abs(np.asarray(b['bias'])-ref)),b['error'])
            assert b['error']<.001
    print('Both forecast locks and all mode, energy, rejection and contact summaries verified.')
if __name__=='__main__':replay()
