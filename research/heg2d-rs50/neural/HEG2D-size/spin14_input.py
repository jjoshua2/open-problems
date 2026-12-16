# SPDX-License-Identifier: Apache-2.0
"""Cap a one-ULP radial cutoff excess before the first draw. Keep the locked file."""
import spin_dense as ex
import numpy as np
from pathlib import Path
import sys

def adapted():
    inst,p=ex.generate()
    h=7*np.sqrt(26*np.pi)
    assert p['cutoff']-h==np.spacing(h)
    p['cutoff']=np.asarray(h)
    return inst,p

root=Path('radius14')
working=root/(ex.k+'_model.npz')
def activate():
    ex.activate()
    ex.run.folder=root
    ex.run.sl.folder=root
    ex.run.mb.cases[ex.run.key(ex.name)]=(str(root),ex.k)
    ex.wf.folder=str(root)
    _,p,_=ex.wf.trial(ex.k)
    p['cutoff']=np.asarray(7*np.sqrt(26*np.pi))
def register():
    ex.cases['dense']=(str(root),ex.k)
    ex.register()
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='setup':
        root.mkdir(exist_ok=True)
        np.savez(working,**adapted()[1])
    elif cmd=='sample':
        import holdout
        holdout.rare40=ex.k
        holdout.long_run()
        holdout.sample(ex.k,1780900,str(root),working)
    elif cmd=='bank':
        activate()
        ex.run.bank(ex.name)
    elif cmd=='check':
        activate()
        ex.run.checks(ex.name)
    elif cmd=='modes':
        register()
        ex.sm.make('dense')
