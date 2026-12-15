# SPDX-License-Identifier: Apache-2.0
"""Recompute every paired energy contrast. Units are microhartrees per electron."""
import json,hashlib
from pathlib import Path
import numpy as np
from replay_triads import pair,stats,sem,combine
from summarize_direct import split
folder=Path('flow')
def run(s):
    z=dict(np.load(folder/f'corr{s}.npz'))
    z['joint']=np.load(folder/f'bridge{s}.npz')['joint']
    ref=np.load((folder if s>=642891 else Path('direct'))/f'{s}.npz')
    x=ref['a'][:,:,2:54].reshape(24,400,26,2)
    t=np.exp(2j*np.pi*x)
    spin=(abs(t[:,:,:13].sum(2)-t[:,:,13:].sum(2))**2).sum(-1)/26
    density=(abs(t.sum(2))**2).sum(-1)/26
    info=dict(base=int(ref['base']),rates=ref['rates'].mean(0).tolist(),
              rhat=dict(energy=split(z['base'][:,:,1]),spin=split(spin),charge=split(density),
                        weight=split(z['full'][:,:,0])),results={},sensitivity={})
    for name,a in z.items():
        m,y,l,over=stats(a)
        se=max(sem(y.mean(1)),23*sem(l),*(sem(y.reshape(-1,n).mean(1)) for n in (20,50,100,200)))
        info['results'][name]=[m,se]
        info[name+'_overlap']=over
    for a,b in [('full','base'),('shared','base'),('full','shared'),('base','joint'),('full','joint')]:
        contrast=a+'-'+b
        info['results'][contrast]=pair(z[a],z[b])
        jack=stats(z[a])[2]-stats(z[b])[2]
        halves=[stats(z[a][:,i:i+200])[0]-stats(z[b][:,i:i+200])[0] for i in (0,200)]
        info['sensitivity'][contrast]=dict(halves=halves,range=[jack.min(),jack.max()])
    return info
def summary():
    seeds=[642831,642832,642891,642892]
    rows={s:run(s) for s in seeds}
    totals={}
    for name in rows[seeds[0]]['results']:
        a,b,c,d=[rows[s]['results'][name] for s in seeds]
        r,t=combine([a,c]),combine([b,d])
        totals[name]=dict(archived=combine([a,b]),fresh=combine([c,d]),by_base=[r,t],both=combine([r,t]))
    return dict(rows=rows,totals=totals)
if __name__=='__main__':
    path=folder/'summary.json'
    result=summary()
    for k,item in result['totals'].items():
        print(k,np.round(item['archived'],4),np.round(item['fresh'],4),np.round(item['both'],4))
    for s,row in result['rows'].items():
        print(s,row['rhat'],row['full_overlap'],row['sensitivity']['full-base'])
    dump=json.dumps(result,indent=2,allow_nan=False)
    if path.exists():
        def compare(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:compare(a[k],b[k])
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
        compare(json.loads(dump),json.loads(path.read_text()))
        print('Replay passed')
    else:path.write_text(dump)
