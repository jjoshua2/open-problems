# SPDX-License-Identifier: Apache-2.0
"""Evaluate the separate compact/Coulomb 8 samples, keeping the first four runs separate."""
from replay_balance import *
holdout=[648221,648222]
pairs=[('wide8','base'),('wide8','wide5'),('wide5','base'),('wide8','repeat8'),('wide5','repeat5'),
       ('c175t0','c100t0'),('c175t0','wide5'),('c175t0','wide8'),('c175t0','base')]
def confirm(s):
    data=dict(np.load(root/f'arms{s}.npz'))
    data.update(dict(np.load(root/f'hold{s}.npz')))
    assert all(y.shape==(24,400,2) and np.isfinite(y).all() for y in data.values())
    raw=np.load(root/f'{s}.npz')
    assert raw['base']==(310052 if s%2 else 685120) and raw['mix']==2
    log=np.logaddexp(data['base'][:,:,0],data['wide8'][:,:,0]+16.26)
    assert abs(log).max()<1.e-9
    d={k:moment(y,np.zeros((24,400))) for k,y in data.items()}
    results={k:difference(t) for k,t in d.items()}
    rhat=dict(energy=split(d['wide8'][1]),relative=split(data['wide8'][:,:,0]-data['base'][:,:,0]),
              sampler=split(raw['extra']))
    for a,b in pairs:
        results[a+'-'+b]=difference(d[a],d[b])
        rhat[a+'-'+b]=split(d[a][1]-d[b][1])
    return dict(results=results,overlap={k:float(z[3]) for k,z in d.items()},rhat=rhat,
                structure=structural(raw),density_error=float(abs(log).max()),acceptance=raw['rates'].mean(0).tolist())

def repeat():
    rows={str(s):confirm(s) for s in holdout}
    total={}
    for k in rows[str(holdout[0])]['results']:
        v=[r['results'][k] for r in rows.values()]
        runs=[a['value'] for a in v]
        total[k]=dict(pooled=combine(runs),runs=runs,halves=np.mean([a['halves'] for a in v],axis=0).tolist())
    for a,b in pairs:
        k=a+'-'+b
        print(k,np.round(total[k]['pooled'],5))
    return dict(runs=rows,total=total)

if __name__=='__main__':
    data=repeat()
    path=root/'confirmation.json'
    if '--write' in sys.argv:
        with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False)
    else:check(data,json.loads(path.read_text()))
