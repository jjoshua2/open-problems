# SPDX-License-Identifier: Apache-2.0
"""Export standalone per-depth adapters. The step count is a constant of the adapter."""
from pathlib import Path
import numpy as np
def export():
    p0=Path('combined/states')
    source=(p0/'state.py').read_text()
    for n in [18,24]:
        dest=Path(f'geometry/steps{n}')
        dest.mkdir(exist_ok=True,parents=True)
        assert source.count('fori_loop(0,12,')==2 and source.count('p/12.')==2
        script=source.replace('fori_loop(0,12,',f'fori_loop(0,{n},').replace('p/12.',f'p/{n}.')
        (dest/'state.py').write_text(script)
        for b in (310052,685120):
            w=dict(np.load(p0/f'joint_{b}.npz'))
            p=w['triad_flow']
            a=w['charge_delta']
            factor=n/12
            w['triad_flow']=factor*p
            assert abs(w['triad_flow']).sum()/n<.48
            for tag,d in [('scaled',factor*a),('increment',a-(factor-1)*p/np.sqrt(26))]:
                w['charge_delta']=d
                np.savez(dest/f'{tag}_{b}.npz',**w)
if __name__=='__main__':export()
