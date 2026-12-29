"""Unweighted per-site statistics on the original saved draws. Use the pinned diagnostic runtime."""
from pathlib import Path
import csv, hashlib, json, sys
import numpy as np
from qrec_verify import stats as S
from qrec_verify.spin_watch import inspect_block
from geometry import instance


def group(e,n):
    dev=np.sort(abs(e.ravel()-np.median(e.ravel())))[::-1]
    def hill(k):
        if not dev[k] or dev[k]==dev[0]:
            return None
        return 1/np.log(dev[:k]/dev[k]).mean()
    s=S.sigma_estimates(e)
    return dict(mean=e.mean(),variance_per_site=e.var()*n,
                chain=e.mean(1).std(ddof=1)/np.sqrt(len(e)),sigma=s['sigma'],
                block=s['sigma_blocking'],iat=s['sigma_iat'],
                hill=[hill(int(np.sqrt(e.size))),hill(e.size//100)])


def contrast(a,b):
    return (a['mean']-b['mean'])/np.hypot(a['chain'],b['chain'])


def row(path):
    z=np.load(path)
    info=json.loads(str(z['info']))
    st=Path(info['state'])
    assert hashlib.sha256(st.read_bytes()).hexdigest()==info['sha256']
    raw=np.load(st)
    model=instance(str(raw['name']))
    n=len(raw['f'])
    xs=z['xs']
    q=z['o']
    e=q[...,4]/n
    c,t=e.shape
    stats=z['a']
    assert (c,t)==(info['chains'],info['steps'])
    assert np.isfinite(q).all() and not stats[:,5].any()
    assert (abs(xs)==1).all() and (xs.sum(2)==0).all()
    moves=stats[:,2:4].sum(1)/(n*t*info['thin'])
    repeats=np.all(xs[:,1:]==xs[:,:-1],axis=2)
    runs=max(int(np.diff(np.r_[-1,np.flatnonzero(~r),t-1]).max()) for r in repeats)
    hist=[]
    alert=None
    for end in range(16,t+1,16):
        check,_,flags=inspect_block(e[:,:end],16,['stored']*(c//2)+['random']*(c//2),hist)
        hist.append(flags)
        if check['would_stop'] and alert is None:
            alert=[end,check['would_stop']]
    a,b=group(e[:c//2],n),group(e[c//2:],n)
    dev=e-e.mean()
    return dict(info=info,model=model,n=n,all=group(e,n),stored=a,random=b,start_z=contrast(a,b),
                halves_z=S.halves_z(e),rhat=S.rhat(e)['rhat'],longest=runs,min_moves=moves.min(),
                mean_moves=moves.mean(),stop=alert,extrema=[e.min(),e.max()],
                max_variance_share=np.max(dev**2)/np.sum(dev**2),
                shifts=int(stats[:,6].sum()),max_R=q[...,1].max()),e


def decide(paths,baseline):
    (a,x),(b,y)=map(row,paths)
    assert x.shape==y.shape and a['model']==b['model']
    for key in ('sha256','scale','quadratic','mix','burn','thin','steps','chains'):
        assert a['info'][key]==b['info'][key]
    assert a['info']['seed']!=b['info']['seed']
    ref=baseline[a['model']]
    listed,err=float(ref['listed_energy']),float(ref['listed_sigma'] or 0)
    prev,se=float(ref['our_energy']),float(ref['our_sigma'] or 0)
    g=group(np.concatenate([x,y]),a['n'])
    z=contrast(a['all'],b['all'])
    failed=[]
    for r in a,b:
        r['z_listed']=(listed-r['all']['mean'])/np.hypot(err,r['all']['sigma'])
        if min(r['all']['hill'])<2: failed.append('pooled tail')
        if r['min_moves']==0 or r['longest']==x.shape[1]: failed.append('immobile')
        if r['stop']: failed.append('stop')
        if abs(r['start_z'])>=3: failed.append('starts')
        if r['all']['variance_per_site']>=.01: failed.append('variance')
        if r['z_listed']<=3: failed.append('listed margin')
    if abs(z)>=2.5: failed.append('seed mismatch')
    zprev=(prev-g['mean'])/np.hypot(se,g['sigma'])
    return dict(runs=[a,b],all=g,seed_z=z,listed=listed,listed_sigma=err,prior=prev,
                prior_sigma=se,prior_z=zprev,issues=sorted(set(failed)),
                clean=not failed,record=not failed and zprev>3,
                min_group_hill=min(min(r[k]['hill']) for r in (a,b) for k in ('stored','random')))


def main():
    baseline={r['instance_id']:r for r in csv.DictReader(open('baseline.csv'))}
    if sys.argv[1]=='pilot':
        data={Path(p).stem:row(p)[0] for p in sys.argv[2:]}
    else:
        data={}
        for left in sys.argv[1:]:
            right=left.replace('70219','80341').replace('395041','681037')
            assert right!=left
            d=decide([left,right],baseline)
            data[d['runs'][0]['model']]=d
    print(json.dumps(data,allow_nan=False,indent=2,default=lambda x:x.item()))


if __name__=='__main__':
    main()
