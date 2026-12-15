# SPDX-License-Identifier: Apache-2.0
"""Recompute energy, angular controls, structure and projection checks."""
from pathlib import Path
import json,sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HEG2D-spin-charge'))
from replay_signed import contrast,stats,combine,split
root=here/'order'
new=[644931,644932,645051,645052]
hold=[645181,645182]
crystals=[644813,644814,644815]
def mean(z):
    return contrast(dict(t=np.stack([np.zeros_like(z),z],2)),dict(t=1))['value']
def summarize(s):
    d=np.load(root/f'peaks{s}.npz')
    keys=d['keys']
    p=d['S']
    a=d['values']
    series={f'{i},{j}':mean(p[:,:,m]) for m,(i,j) in enumerate(keys)}
    peaks={k:mean(a[:,:,j]) for j,k in enumerate(['mean','max','square','axis','weakest'])}
    return dict(peaks=peaks,power=series)
def solid(s):
    d=np.load(root/f'xtal{s}.npz')
    r=np.load(root/f'proj{s}_{36 if s==644815 else 12}.npy')
    a={'pin':r[:,:,:2],'proj':r[:,:,2:]}
    mean_pin=mean(d['e'])
    y=contrast(a,dict(proj=1)) if s!=644815 else None
    if s==644815:
        # the subset has 50 observations per chain, use chain jackknife
        def value_short(z):
            m,v,loo,_=stats(z)
            return np.array([m]),v.mean(1),loo
        def estimate(c):
            m,v,loo=[sum(c[k]*v for k,v in zip(c,col)) for col in zip(*(value_short(a[k]) for k in c))]
            return [m[0],max(v.std(ddof=1),23*loo.std(ddof=1))/np.sqrt(24)]
        proj=estimate(dict(proj=1))
        delta=estimate(dict(proj=1,pin=-1))
    else:
        proj=y['value']
        delta=contrast(a,dict(proj=1,pin=-1))['value']
    return dict(**summarize(s),pin=mean_pin,proj=proj,transfer=delta,overlap=stats(a['proj'])[3],
                accept=d['rates'].mean(),rhat=split(d['e']))
def analyze(s):
    d=dict(np.load(root/f'obs{s}.npz'))
    d.update({'next_'+k:v for k,v in np.load(root/f'next{s}.npz').items()})
    if s in new:
        d.update({'shear_'+k:v for k,v in np.load(root/f'shear{s}.npz').items()})
    for k,v in np.load(root/f'repeat{s}.npz').items():
        d['repeat' if k=='tied' else 'repeat_'+k]=v
    raw=np.load(root/f'{s}.npz')
    assert max(abs(d['base'][:,:,0]).ravel())<1.e-9 and all(z.shape==(24,400,2) and np.isfinite(z).all() for z in d.values())
    r={k:contrast(d,{k:1,'base':-1}) for k in d if k!='base'}
    for k,b in [('tensor_tensor0.01','tensor_vector0.01'),('tensor_quad0.01','tensor_vector0.01'),
                ('tensor_tensor0.01','tensor_quad0.01'),('repeat_linear','repeat_reuse'),('repeat_linear','repeat_bare'),('repeat_single','next_compact'),('repeat_linear','next_compact'),('next_compact','repeat'),('next_compact','next_pair'),('next_compact','next_light')]:
        r[k+'-'+b]=contrast(d,{k:1,b:-1})
    for k in d:
        if k.startswith('repeat_'):r[k+'-repeat']=contrast(d,{k:1,'repeat':-1})
    r['base']=contrast(d,dict(base=1))
    out=summarize(s)
    out.update(results=r,acceptance=raw['rates'].mean(0).tolist(),
               rhat=dict(energy=split(d['base'][:,:,1]),log_density=split(raw['extra']),
                         order=split(np.load(root/f'peaks{s}.npz')['values'][:,:,1]),
                         tensor=split(stats(d['tensor_tensor0.01'])[1]-stats(d['base'])[1]),
                         next=split(stats(d['next_compact'])[1]-stats(d['base'])[1])),
               overlap={k:stats(z)[3] for k,z in d.items()})
    return out
def pool(r):
    y=[combine(r[::2]),combine(r[1::2])]
    return dict(byBase=y,pooled=combine(y))
def historical():
    rows={}
    for seed in [644371,644372,644491,644492]:
        data=dict(np.load(root/f'transfer{seed}.npz'))
        r={k:contrast(data,{k:1,'base':-1})['value'] for k in data if k!='base'}
        r['linear-reuse']=contrast(data,dict(linear=1,reuse=-1))['value']
        rows[seed]=dict(changes=r,weights={k:stats(v)[3] for k,v in data.items()})
    totals={k:pool([z['changes'][k] for z in rows.values()]) for k in r}
    print('historical linear minus quadratic',totals['linear-reuse']['pooled'])
    return dict(runs=rows,results=totals)
def replay():
    c={s:solid(s) for s in crystals}
    for s,r in c.items():print(s,*[np.round(r[k],3) for k in ['pin','proj','transfer']],r['rhat'])
    d={s:analyze(s) for s in new}
    results={k:pool([t['results'][k]['value'] for t in d.values()]) for k in d[new[0]]['results']}
    for k,v in results.items():print(k,np.round(v['pooled'],5))
    means={tag:{k:pool([t[tag][k] for t in d.values()])['pooled'] for k in d[new[0]][tag]} for tag in ['power','peaks']}
    h={s:analyze(s) for s in hold}
    a={**d,**h}
    both={k:dict(hold=combine([t['results'][k]['value'] for t in h.values()]),
                 **pool([t['results'][k]['value'] for t in a.values()])) for k in h[hold[0]]['results']}
    for k,v in both.items():print('extra',k,np.round(v['hold'],5),np.round(v['pooled'],5))
    allmeans={tag:{k:pool([t[tag][k] for t in a.values()])['pooled'] for k in d[new[0]][tag]} for tag in means}
    return dict(historical=historical(),crystals=c,direct=d,results=results,structure=means,validation=h,combined=both,allstructure=allmeans)
if __name__=='__main__':
    data=replay()
    file=root/'summary.json'
    if file.exists():
        def check(x,y):
            if isinstance(x,dict):
                assert set(x)==set(y)
                for k in x:check(x[k],y[k])
            else:np.testing.assert_allclose(x,y,atol=1.e-8,rtol=0)
        check(json.loads(file.read_text()),json.loads(json.dumps(data)))
    else:file.write_text(json.dumps(data,indent=2,allow_nan=False))
