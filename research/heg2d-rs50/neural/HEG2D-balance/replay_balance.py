# SPDX-License-Identifier: Apache-2.0
"""Validate the archived draws and compute paired estimates and mixing diagnostics."""
from pathlib import Path
import numpy as np
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HEG2D-laws'))
from replay_laws import difference,moment,split,pool,combine,sem,check,root as archive
root=here/'balance'
ids=[648011,648012,648113,648114]

def structural(raw):
    x=raw['a'][:,:,2:54].reshape(24,400,26,2)
    k=np.array([[5,2],[5,-2],[2,5],[2,-5]])
    S=abs(np.exp(2j*np.pi*(x@k.T)).sum(2))**2/26
    return [split(z) for z in [S.mean(2),*S.transpose(2,0,1)]]

def evaluate(s):
    data={}
    for tag in ('arms','drift','trace'):
        data.update(dict(np.load(root/f'{tag}{s}.npz')))
    assert all(y.shape==(24,400,2) and np.isfinite(y).all() for y in data.values())
    raw=np.load(root/f'{s}.npz')
    assert raw['base']==(310052 if s%2 else 685120) and raw['mix']==int(s in ids[2:])
    log=data['wide5'][:,:,0]
    if s in ids[2:]:log=np.logaddexp(data['base'][:,:,0],log+10.295)
    assert abs(log).max()<1.e-9
    d={k:moment(y,np.zeros((24,400))) for k,y in data.items()}
    results={}
    def add(a,b):
        results[a+'-'+b]=difference(d[a],d[b])
    for k in d:
        results[k]=difference(d[k])
        if k!='wide5':add(k,'wide5')
        if k!='base':add(k,'base')
    for k in ['5','8']:
        for name in ['repeat','smooth','bare']:add('wide'+k,name+k)
    for name in ['low','mid','high','score','kinetic','boost','large']:
        add(name+'8','learned8')
    for c in (50,100,150,175,200):
        for t in (0,5,10):
            name=f'c{c}t{t}'
            if t:add(name,f'c{c}t0')
            add(name,'wide8')
            if c!=100:add(name,f'c100t{t}')
    for a,b in [('c150t0','large8'),('c100t0','score8'),('c200t10','c175t0'),('c200t0','c175t0')]:add(a,b)
    rhat=dict(energy=split(d['wide5'][1]),relative=split(data['wide5'][:,:,0]-data['base'][:,:,0]),
              sampler=split(raw['extra']))
    for k in ('base','wide8','repeat5','c175t0','c200t10'):
        rhat[k]=split(d[k][1]-d['wide5'][1])
    return dict(results=results,overlap={k:float(z[3]) for k,z in d.items()},rhat=rhat,
                structure=structural(raw),density_error=float(abs(log).max()),acceptance=raw['rates'].mean(0).tolist())

def points():
    err=[]
    for s in [647011,647012]:
        ix,_,local=np.load(root/f'point{s}.npy').T
        np.testing.assert_array_equal(ix,np.arange(50,9600,400))
        err.extend(abs(local-np.load(archive/f'point{s}.npy')[:,0]))
    assert max(err)<.002
    pairs=[]
    for s in ids[:2]:
        ix,_,local=np.load(root/f'point{s}.npy').T
        np.testing.assert_array_equal(ix,np.arange(6,9600,25))
        ibp=np.load(root/f'arms{s}.npz')['wide5'][:,:,1].ravel()[ix.astype(int)]
        gap=local-ibp
        pairs.append([float(gap.mean()),max(sem(gap),sem(gap.reshape(24,-1).mean(1)))])
    return dict(historical_error=float(max(err)),runs=pairs,point_minus_integrated=combine(pairs))

def replay():
    rows={str(s):evaluate(s) for s in ids}
    total={}
    for k in rows[str(ids[0])]['results']:
        v=[r['results'][k] for r in rows.values()]
        runs=[a['value'] for a in v]
        total[k]=dict(**pool(runs),direct=combine(runs[:2]),bridge=combine(runs[2:]),
                      halves=np.mean([a['halves'] for a in v],axis=0).tolist(),
                      omit=[float(np.delete(np.array(runs)[:,0],i).mean()) for i in range(4)])
    for k in ['wide5-base','wide8-base','wide5-repeat5','wide8-repeat8','wide8-wide5',
              'score8-learned8','kinetic8-learned8','large8-learned8','c100t10-c100t0',
              'c175t0-wide5','c200t10-wide5','c200t10-base']:
        print(k,np.round(total[k]['pooled'],5))
    prior={str(s):structural(np.load(archive/f'{s}.npz')) for s in [647011,647012,647113,647114]}
    return dict(runs=rows,total=total,points=points(),prior_structure=prior)

if __name__=='__main__':
    data=replay()
    path=root/'summary.json'
    if '--write' in sys.argv:
        with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False)
    else:check(data,json.loads(path.read_text()))
