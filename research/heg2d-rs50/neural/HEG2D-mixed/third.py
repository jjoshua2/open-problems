# SPDX-License-Identifier: Apache-2.0
"""Independent 26/50 replication, reusing the exact bridge transition."""
import sys
from pathlib import Path
import numpy as np
from report import save

def run():
    src=Path('../HEG2D-response/bridge.py').read_text()
    for old,new in [('8174023','6301511'),('3391000','5100000'),
                    ('24,180,240','24,240,240'),('archive/bridge.npz','archive/third.npz'),
                    ('par=params()','x[1::2]=.5+.14*(x[1::2]-.5)\n    par=params()')]:
        assert src.count(old)==(2 if old.startswith('archive') else 1)
        src=src.replace(old,new)
    ns={'__name__':'third_bridge'}
    exec(compile(src,'third_bridge','exec'),ns)
    Path('archive').mkdir(exist_ok=True)
    if '--generate' in sys.argv:
        ns['draw']()
    report=ns['analyze']()
    a=np.load('archive/third.npz')
    report['refresh_first']=[int(x) for x in a['refresh'][0]]
    report['refresh_after']=int(a['refresh'][1:].sum())
    report['min_accept']=float(a['rates'].min())
    report['mode_groups']=[a['mode'][i::2].mean() for i in range(2)]
    save('third.json',report)


if __name__=='__main__':
    run()
