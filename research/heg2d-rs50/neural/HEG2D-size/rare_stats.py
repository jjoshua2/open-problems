# SPDX-License-Identifier: Apache-2.0
"""Influence and split checks from raw conditional quadrature sums."""
from contact_energy import score
from base import *

def diagnose(z,o):
    a=score(z,o)
    w=np.exp(o[:,:,0])
    e=o[:,:,1]
    q,m,h=z.transpose(2,0,1)
    E=(w*e).sum()/w.sum()
    g=a['saving'][0]
    inf=(E*m-h-g*(w+m)+m.mean()*w*(e-E)/w.mean())/(w+m).mean()
    ds=[score(z[s],o[s])['saving'] for s in splits]
    tests=[abs(x[0]-y[0])/np.hypot(x[1],y[1]) for x,y in zip(ds[::2],ds[1::2])]
    a.update(influence_rhat=rhat(inf),core_rhat=rhat(q),split_z=tests,split_estimates=ds)
    a['flags']=[]
    for key in ['core_overlap','global_overlap']:
        if a[key][0]<.15 or a[key][1]>.25:a['flags'].append(key)
    if max(tests)>3:a['flags'].append('split')
    if max(a['influence_rhat'],a['core_rhat'])>1.05:a['flags'].append('rhat')
    return a

def table():
    d={}
    for path in sorted(Path('rare').glob('*.npz')):
        a=np.load(path)
        v={j:diagnose(a['z'][:,:,i],a['original'][:,:,i]) for i,j in enumerate(['plain','outer'])}
        d[path.stem]=v
        for b in v.values():print(path.stem,np.round(b['saving'],8),b['flags'],b['influence_rhat'],b['split_z'])
    return d
if __name__=='__main__':save('rare_stats.json',table())
