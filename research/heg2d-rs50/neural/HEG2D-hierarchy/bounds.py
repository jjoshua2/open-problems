# SPDX-License-Identifier: Apache-2.0
"""Only NumPy and the archived JSON files are required for the probability bounds."""
import numpy as np
import json
from pathlib import Path

def table():
    w=json.loads(Path('witness.json').read_text())
    scales=w['scales']
    for k,r in w['cases'].items():
        a=np.array(r['original'])[1:]
        b=np.array(r['capped'])[1:]
        i=a.min(1).argmax()
        assert np.isfinite(a).all() and np.isfinite(b).all()
        print(k,scales[1+i],int(np.floor(a[i].min())),round(b.max(),2))
        assert a[i].min()>700 and b.max()<0.
    print('Log probability bound for a scan over 15 scales at threshold 1200:',np.log(15)-1200)
    d=json.loads(Path('escape.json').read_text())
    for k in ('mode','log','acceptance'):
        print(k,np.array([r[k] for r in d]).reshape(-1,4,8)[-8:].mean((0,2)))
    for k,r in json.loads(Path('audit.json').read_text()).items():
        n=int(k.split('_')[0])
        def adjusted(key):
            return 2*np.array(r[key])[1:]+2*n*np.log(np.array(r['scales'][1:])[:,None])
        print(k,round(adjusted('original').min(1).max(),2),round(adjusted('capped').max(),2))
        assert adjusted('capped').max()<0
    for k,r in json.loads(Path('clusters.json').read_text()).items():
        assert np.max(r['capped_simple']['log_volume_adjusted'][1:])<0,k
    for k,r in json.loads(Path('shapes.json').read_text()).items():
        assert max(q[1] for q in r.values())<0,k
if __name__=='__main__':table()
