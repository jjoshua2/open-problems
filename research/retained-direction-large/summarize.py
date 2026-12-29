"""Pool two prespecified, equal-budget screens without sharing training or production draws."""
import json
from pathlib import Path
import numpy as np

def combine(values):
    a=np.array(values)
    assert a.shape==(2,2)
    return [a[:,0].mean(),np.linalg.norm(a[:,1])/2]

def spin(n):
    a=json.load(open(f'confirm-{n}.json'))['half']
    b=json.load(open(f'controls-{n}.json'))['tests']
    r=dict(seed=[s['info']['seed'] for s in a])
    for key in ['energy','vs_parent']:
        r[key]=combine([s['steps'][-1]['history'][key] for s in a])
    r['paired_history_minus_reset']=[combine([s['steps'][i]['history_minus_reset'] for s in a]) for i in range(6)]
    r['paired_history_minus_parent']=[combine([s['steps'][i]['history']['vs_parent'] for s in a]) for i in range(6)]
    r['ablation']={k:{stat:combine([s['variants'][k][stat] for s in b]) for stat in ['paired','total_variance','variance_change']} for k in b[0]['variants']}
    np.testing.assert_allclose(r['ablation']['half']['paired'],r['vs_parent'],rtol=1.e-10,atol=1.e-14)
    r['hill']=[s['steps'][-1]['history']['tail'] for s in a]
    return r

def hub(n):
    a=json.load(open(f'result-{n}.json'))['tests']
    d=json.load(open(f'diag-{n}.json'))['tests']
    out={'channel':{k:a[0]['result'][k][-1] for k in ['history','reset','history_minus_reset']}}
    if len(d)==2:
        out['diagonal']={k:{stat:combine([s['result'][k][-1][stat] for s in d]) for stat in ['paired','raw']} for k in ['history','history_half','reset','reset_half','freeH','freeH_half']}
    return out

if __name__=='__main__':
    out=dict(pyro64=spin(64),shuri96=spin(96),u8=hub(8),u4=hub(4))
    Path('screen.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for name,record in out.items():
        print(name,record.get('vs_parent',record.get('diagonal')))
