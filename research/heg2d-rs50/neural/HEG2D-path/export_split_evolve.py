# SPDX-License-Identifier: Apache-2.0
"""Keep the eight-step map and add the wider kernel to its amplitude only."""
from pathlib import Path
import json,shutil
root=Path('evolve')
def export():
    info=json.loads((root/'split.json').read_text())
    assert info['spec']==[[1.,2.],[[0.,1.5]]*8,True]
    c,a,d,b=info['a']
    dest=root/'split'
    dest.mkdir(exist_ok=True)
    src=(root/'path/state.py').read_text()
    start=src.index('BETA,DEPTH,A0,A1=')
    src=src[:start]+f'BETA,DEPTH,A0,A1,C0,C1=2.,8,{a},{b},{c},{d}\n'+src[src.index('\ndef real_kernel',start):]
    src=src.replace('def real_kernel(x):','def real_kernel(x,beta=BETA):').replace('**2*BETA*r*r','**2*beta*r*r')
    src=src.replace('        return z+1.5*g,amp-', '''        broad=real_kernel(z,1.)[0]
        amp=amp-2*j.where(i==0,C0,C1/(DEPTH-1))*broad
        return z+1.5*g,amp-''')
    (dest/'state.py').write_text(src)
    for b in [310052,685120]:
        name=f'scaled_{b}.npz'
        shutil.copyfile(root/'path'/name,dest/name)
if __name__=='__main__':export()
