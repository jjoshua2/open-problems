# SPDX-License-Identifier: Apache-2.0
"""One fresh high-density extrapolation. No change to the frozen 25 scripts."""
import collective as c, corner_change as cc, predict25 as ft, projected as pj, mode_bank as mb
from base import *
import sys
name='test12'
k='29_P_29_0_12'
def activate():
    mb.cases[name]=('challenge',k)
    ft.folder='challenge'
    ft.tests={name:k}

def forecast():
    activate()
    r=12
    cont=c.continuum(r)
    d=c.cell(name)
    return dict(continuum=cont,cost_change=d,
        I=cont['constant']['harmonic'][2],power=150*(10/r)**(4/3),
        motion=d['spectral']['harmonic'][0],amplitude=d['spectral']['harmonic'][1],
        delta_I=d['spectral']['harmonic'][2],projection=pj.forecast(name))

def run(arg):
    activate()
    if arg=='setup':
        Path(ft.folder).mkdir(exist_ok=True)
        inst,p,b=ft.trial(k)
        save('instances/'+k+'.json',inst)
        np.savez(ft.file(k),**p)
        d=forecast()
        save('forecast12.json',d)
        print({j:t for j,t in d.items() if not isinstance(t,dict)},d['projection']['shift'])
    elif arg=='sample':
        from draw_size import sample
        import holdout
        holdout.rare40=k
        holdout.long_run()
        sample(k,1773100,ft.folder,ft.file(k))
    elif arg=='bank':
        import size_eval
        size_eval.run(k,ft.folder,ft.file(k))
        mb.make(name)
        cc.make(name)
        cc.slopes(name)
    elif arg=='report':
        save('projected/'+name+'.json',pj.process(name))
        save('changes12.json',cc.assess(name))
    elif arg=='check':
        import mode_checks as mc,size_checks
        save('extra_checks.json',dict(pressure=mc.screen(name),
            state=size_checks.checks(k,ft.file(k),ft.folder,dict(primary=np.load(ft.file(k))['p']))))
    else:raise ValueError(arg)
if __name__=='__main__':run(sys.argv[1])
