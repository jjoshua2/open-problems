# SPDX-License-Identifier: Apache-2.0
import json,numpy as np
from replay_triads import report,stats,sem,combine
from scipy.stats import rankdata
from scipy.special import ndtri
seeds=[642817,642819,642818,642820]
def split(v):
    def calc(x):
        z=ndtri((rankdata(x).reshape(48,200)-.375)/(x.size+.25))
        return float(np.sqrt(199/200+z.mean(1).var(ddof=1)/z.var(1,ddof=1).mean()))
    return max(calc(v),calc(np.abs(v-np.median(v))))
def diagnostic(s):
    raw=np.load(f'direct/{s}.npz')
    d=dict(np.load(f'direct/v{s}.npz'))
    y=raw['a'][:,:,2:54].reshape(24,400,26,2)
    z=np.exp(2j*np.pi*y)
    spin=(abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26
    charge=(abs(z.sum(2))**2).sum(-1)/26
    e=d['all'][:,:,1]
    assert abs(d['all'][:,:,0]).max()<1.e-11
    err=max([sem(e.mean(1))]+[sem(e.reshape(-1,k).mean(1)) for k in (20,50,100,200)])
    info=dict(energy=[float(e.mean()),float(err)],base=int(raw['base']),acceptance=raw['rates'].mean(0).tolist(),
              rhat=dict(energy=split(e),spin1=split(spin),charge1=split(charge),correction=split(raw['a'][:,:,1])),
              overlap={key:float(stats(t)[3]) for key,t in d.items()})
    for a,b in [('all','joint'),('charge','pair'),('twelve','joint'),('all','charge')]:
        x=d[a];v=d[b]
        diff=stats(x)[2]-stats(v)[2]
        halves=[stats(x[:,i:i+200])[0]-stats(v[:,i:i+200])[0] for i in [0,200]]
        info[a+'-'+b]=dict(halves=halves,loo=[diff.min(),diff.max()])
    return info
if __name__=='__main__':
    result=dict(ibp=report(seeds,'direct'),local=report(seeds,'direct',2))
    rows={s:diagnostic(s) for s in seeds}
    result['diagnostics']=rows
    for s,r in rows.items():
        print(s,r['energy'],r['rhat'],r['all-joint'],r['charge-pair'])
    result['full_energy']={b:combine([r['energy'] for r in rows.values() if r['base']==b]) for b in (310052,685120)}
    print(result['full_energy'])
    with open('direct.json','w') as f: json.dump(result,f,indent=2,allow_nan=False)
