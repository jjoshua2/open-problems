# SPDX-License-Identifier: Apache-2.0
"""Retest unresolved Hessian probes with both rank-one shifts before sampling.

On a second failure, collect only the predeclared tail stress diagnostic.
No energy contrast is calculated or promoted for such a state.
"""
import sys
import numpy as np
from base21 import Parent,base,sha,compact,OUT,Path,read
from ablate21 import PIN,STEPS
from direct_tails import INDEX,investigate

def assess(name):
    s=Parent(name)
    c=read(OUT/(name+'jax.json'))
    pilot=read(OUT/(name+'check.json'))
    assert s.ids==pilot['ids']
    assert c['points']==19 and c['dlog']<1.e-7 and c['dgrad']<1.e-6
    if c['dT']<.0001:
        return True
    h=read(OUT/(name+'pole.json'))
    assert h['reference']==sha(OUT/(name+'ref.npz')) and len(h['checks'])==19
    assert h['source']==sha(Path('work/window21/rounds/state.py'))
    m=h['summary']
    assert m['shiftSpread']<.0001 and m['maxAmplitudeError']<1.e-7 and m['dgrad']<1.e-6
    # Only one distinct high-gradient pilot point and its symmetry copies
    # may differ on the raw Hessian. Keep any shifted failures visible.
    ok=np.ones(19,bool)
    ok[[8,12,15,18]]=False
    assert np.max(abs(np.subtract(c['T'],pilot['kinetic']))[ok])<.0001
    return m['kineticError']<.0001

def stress(key):
    from angle21 import compare
    name='star'+key
    s=Parent(name)
    assert s.ids==read(OUT/'ablateBuild.json')['members'][key]['ids']
    assert (INDEX/'verifier/REVISION').read_text().strip()==PIN
    passed=assess(name)
    label=name+('draw0' if passed else 'stress0')
    base(s,label,21990100+10*list(STEPS).index(key),0,1024,1024,64)
    compact(OUT/(label+'tail.json'),dict(pin=PIN,stat=investigate(label),eligibleDerivative=passed))
    if passed:
        compare('star',name,'stardraw0',label,'ablate'+key+'0')
    else:
        print('Tail diagnostic only',label)

if __name__=='__main__':
    assert __debug__
    for key in sys.argv[1:]:
        stress(key)
