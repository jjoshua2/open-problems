"""Summaries of complete draws. With the pinned candidate verifier on PYTHONPATH."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from qrec_verify import stats as S
from qrec_verify.spin_watch import inspect_block


def group(x):
    mean=x.mean()
    se=x.mean(axis=1).std(ddof=1)/np.sqrt(len(x))
    d=np.sort(abs(x.ravel()-np.median(x)))[::-1]
    def hill(k):
        if k<2 or d[k]<=0 or d[0]==d[k]:
            return None
        return float(1/np.mean(np.log(d[:k]/d[k])))
    return dict(energy=mean,chain_se=se,variance_per_site=x.var()*196,
                hill_sqrt=hill(int(np.sqrt(x.size))),hill_pct1=hill(x.size//100))


def row(file):
    z=np.load(file)
    info=json.loads(str(z['info']))
    e=z["o"][...,4]/196
    n,d=e.shape
    assert np.isfinite(e).all() and (z['a'][:,5]==0).all() and (z["xs"].sum(2)==0).all()
    if info['trap']:
        j=z['a'][:,4]
        return dict(run=info,escaped=int((j>0).sum()),first_move=j.tolist(),median=np.median(j),max=j.max())
    a=z['a'][:,2:4].sum(axis=1)/(196*d*info['thin'])
    g=group(e)
    sigma=S.sigma_estimates(e)
    stored,random=group(e[:n//2]),group(e[n//2:])
    start_z=(stored['energy']-random['energy'])/np.hypot(stored['chain_se'],random['chain_se'])
    x=z['xs']
    repeated=(x[:,1:]==x[:,:-1]).all(axis=2)
    run=max(int(np.diff(np.r_[-1,np.flatnonzero(~r),d-1]).max()) for r in repeated)
    history=[]; stop=None
    for i in range(0,d,16):
        end=min(i+16,d)
        q,_,flags=inspect_block(e[:,:end],end-i,['stored']*(n//2)+['random']*(n//2),history)
        history.append(flags)
        if q['would_stop'] and stop is None:
            stop=(q['would_stop'],end)
    return dict(run=info,all=g,stored=stored,random=random,
                start_z=start_z,halves_z=S.halves_z(e),rhat=S.rhat(e)['rhat'],
                sigma=sigma['sigma'],sigma_iat=sigma['sigma_iat'],sigma_block=sigma['sigma_blocking'],
                cpu_se2=info['cpu']*sigma['sigma']**2,
                moves=a.mean(),min_moves=a.min(),max_identical=run,
                extremes=[e.min(),e.max()],alert=stop,
                sample_sha256=hashlib.sha256(np.ascontiguousarray(z['o']).tobytes()).hexdigest())


def compare(x,y):
    assert x.shape==y.shape
    z=np.concatenate([x,y])
    s=S.sigma_estimates(z)
    return dict(all=group(z),sigma=s['sigma'],sigma_iat=s['sigma_iat'],sigma_block=s['sigma_blocking'],
                between_seed_z=(x.mean()-y.mean())/np.hypot(group(x)['chain_se'],group(y)['chain_se']),
                gap_vs_listed=-.476780-z.mean(),gap_vs_prior=-.476846-z.mean())


if __name__=='__main__':
    inputs={Path(f).stem:f for f in sys.argv[1:]}
    runs={name:row(f) for name,f in inputs.items()}
    out=dict(runs=runs)
    if all('hold-'+str(s) in runs for s in (57013,81233)):
        x,y=[np.load(inputs['hold-'+str(s)])['o'][...,4]/196 for s in (57013,81233)]
        out['holdout']=compare(x,y)
    print(json.dumps(out,allow_nan=False,indent=2,default=lambda v:v.item()))
