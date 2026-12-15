# SPDX-License-Identifier: Apache-2.0
"""Reproduce all paired and chain-level comparisons without JAX or compiled extensions."""
from pathlib import Path
import numpy as np
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HEG2D-trail'))
from replay_trail import moment,split,pool,combine,sem,check
root=here/'laws'
dev=[646311,646312,646313,646314]
fresh=[647011,647012,647113,647114]

def difference(a,b=None):
    m,v,loo=a[:3] if b is None else [r-t for r,t in zip(a[:3],b[:3])]
    err=max(sem(v.mean(1)),23*sem(loo),*(sem(v.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
    return dict(value=[float(m[0]),err],halves=m[1:].tolist(),loo=[float(loo.min()),float(loo.max())])

def evaluate(s):
    data={}
    for tag in ['arms','fit','core']+(['drift'] if s in fresh else []):
        data.update(dict(np.load(root/f'{tag}{s}.npz')))
    assert all(y.shape==(24,400,2) and np.isfinite(y).all() for y in data.values())
    for n in (5,8):np.testing.assert_allclose(data[f'wide{n}'],data[f'core4_{n}'],atol=1.e-7,rtol=0)
    ref='repeat5'
    mix=s in fresh[2:]
    chk=data[ref][:,:,0] if s in fresh[:2] else data['base'][:,:,0]
    if mix:chk=np.logaddexp(chk,data[ref][:,:,0]+25.57)
    assert abs(chk).max()<1.e-9
    d={k:moment(y,np.zeros((24,400))) for k,y in data.items()}
    results={k:difference(a,d[ref]) for k,a in d.items() if k!=ref}
    for k in ('base','repeat5','wide5','wide8'):
        results[k+'_energy']=difference(d[k])
    def add(a,b):results[a+'-'+b]=difference(d[a],d[b])
    for n in (5,6,7,8,9,10,12):
        a=str(n)
        for k in ['repeat','wide','smooth']:add(k+a,'base')
        for k in ['wide','smooth','bare','symmetric','primitive','chord']:add(k+a,'repeat'+a)
        add('wide'+a,'smooth'+a)
        if n!=5:add('wide'+a,'wide5')
    for n in ('5','8'):
        for k in list(d):
            if k.endswith(n) and not k.startswith(('normalized','stein8','learned')) and k!='wide'+n:add(k,'wide'+n)
    if s in fresh:
        for n in ('8','12'):
            for k in ('stein','normalized'):add(k+n,'learned'+n)
    add('end5','smooth5')
    add('end8','smooth8')
    add('decoupled5','smooth5')
    add('opposite5','smooth5')
    # Subtract two paired shifts with their same-run covariance intact.
    for n in [6,7,8,9,10,12]:
        def gap(a,b):
            return [r-t for r,t in zip(d[a][:3],d[b][:3])]
        results[f'gain_change{n}']=difference(gap(f'wide{n}',f'repeat{n}'),gap('wide5','repeat5'))
    rhat=dict(energy=split(data[ref][:,:,1]),weight=split(data[ref][:,:,0]-data['base'][:,:,0]))
    for k in ['base','wide5','wide8','repeat8']:
        rhat[k]=split(d[k][1]-d[ref][1])
    out=dict(results=results,overlap={k:float(z[3]) for k,z in d.items()},rhat=rhat,density_error=float(abs(chk).max()))
    if s in fresh:
        z=np.load(root/f'{s}.npz')
        assert z['base']==(310052 if s%2 else 685120) and z['mix']==float(mix)
        out['acceptance']=z['rates'].mean(0).tolist()
        out['rhat']['sampler']=split(z['extra'])
    return out

def replay():
    output={}
    for ids,key in [(dev,'development'),(fresh,'fresh')]:
        rows={str(s):evaluate(s) for s in ids}
        total={}
        for k in rows[str(ids[0])]['results']:
            runs=[r['results'][k]['value'] for r in rows.values()]
            total[k]=dict(**pool(runs),first_pair=combine(runs[:2]),second_pair=combine(runs[2:]),
                          omit=[float(np.delete(np.array(runs)[:,0],i).mean()) for i in range(4)])
        output[key]=dict(total=total,runs=rows)
        for k in ['repeat5-base','wide5','wide8','wide8-repeat8','wide8-wide5','wide5-base','wide8-base','core6_5-wide5']:
            print(key,k,np.round(total[k]['pooled'],5))
    diffs=[]
    for s in fresh[:2]:
        local,grad,adjust=np.load(root/f'point{s}.npy').T
        integrated=np.load(root/f'arms{s}.npz')['repeat5'][:,50,1]
        assert max(grad)<1.e-6 and max(abs(adjust))<.002
        diffs.extend(local-integrated)
    output['pointwise_minus_integrated']=[float(np.mean(diffs)),sem(diffs)]
    print('pointwise diagnostic',output['pointwise_minus_integrated'])
    return output

if __name__=='__main__':
    data=replay()
    path=root/'summary.json'
    if '--write' in sys.argv:
        with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False)
    else:check(data,json.loads(path.read_text()))
