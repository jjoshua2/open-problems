# SPDX-License-Identifier: Apache-2.0
"""Replay from saved energy series. Units are microhartree per electron."""
from cases import key_for, SELECTED
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata

def sem(x):
    return float(x.std(ddof=1)/np.sqrt(x.size))

def rhat(y):
    def split(x):
        z=ndtri((rankdata(x).reshape(2*len(x),-1)-.375)/(x.size+.25))
        n=z.shape[1]
        return float(np.sqrt(1-1/n+z.mean(1).var(ddof=1)/z.var(1,ddof=1).mean()))
    return max(split(y),split(abs(y-np.median(y))))

def stats(x):
    return max(sem(x.reshape(-1,m).mean(1)) for m in (10,20,40,80,160,320,640) if m<=x.shape[1])

def result(s):
    z=np.load(f'metrics/{s}.npz')
    n=int(s.split('_')[0])
    key=key_for(s)
    inst=json.loads(Path(f'instances/{key}.json').read_text())
    target=min((v for v in inst['rows'] if v['bound_type']=='variational' and not v.get('defect')),key=lambda v:v['energy'])
    goal,sg=[target[k]*1.e6/n for k in ('energy','sigma')]
    assert hashlib.sha256(Path(f'models/{s}/params.npz').read_bytes()).hexdigest()==str(z['sha'])
    e,y=z['base'],z['layer']
    assert e.shape==(32,160) and np.isfinite(e).all() and np.isfinite(y).all()
    b=e[:,::int(z['stride'])]
    assert y.shape[:2]==b.shape
    w=np.exp(y[:,:,0]-y[:,:,0].max())
    w/=w.sum()
    v=y[:,:,1]
    mu=(w*v).sum()
    omit=np.array([np.delete(w*v,i,0).sum()/np.delete(w,i,0).sum() for i in range(len(w))])
    residual=w*w.size*(v-mu)
    diff=residual-b+b.mean()
    loo=omit-(b.sum()-b.sum(1))/(b.size-b.shape[1])
    se=stats(e)
    sd=max(stats(diff),31*sem(loo))
    sm=max(stats(residual),31*sem(omit))
    halves=[slice(None,b.shape[1]//2),slice(b.shape[1]//2,None)]
    chk=Path(f'metrics/check_{s}.json')
    if chk.exists():
        info=json.loads(chk.read_text())
        assert abs(info['target']*1.e6-goal)<1.e-8 and info['local_error']<.001 and info['layer_log_error']<1.e-7
    elif '--partial' not in sys.argv:raise ValueError('Missing JAX check for '+s)
    return dict(target=[goal,sg],base=[e.mean(),se],margin=[goal-e.mean(),np.hypot(sg,se)],
                base_halves=[a.mean() for a in np.hsplit(e,2)],rhat_base=rhat(e),
                layer=[mu,sm],layer_minus_base=[mu-b.mean(),sd],rhat_difference=rhat(diff),
                layer_halves=[np.sum(w[:,sl]*v[:,sl])/w[:,sl].sum() for sl in halves],
                overlap=1/(w.size*np.sum(w*w)),max_weight=float(w.max()),acceptance=z['rates'].mean(0).tolist(),
                seed=int(z['seed']),sha256=str(z['sha']))
def confirmation(s,r):
    z=np.load(f'metrics/confirm_{s}.npz')
    e=z['base']
    assert str(z['sha'])==r['sha256'] and int(z['seed'])!=r['seed']
    assert e.shape==(32,640) and np.isfinite(e).all()
    se=stats(e)
    return dict(seed=int(z['seed']),base=[e.mean(),se],rhat_base=rhat(e),
                base_halves=[a.mean() for a in np.hsplit(e,2)],
                margin=[r['target'][0]-e.mean(),np.hypot(r['target'][1],se)],
                agreement_sigma=abs(e.mean()-r['base'][0])/np.hypot(se,r['base'][1]))
def check(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:check(a[k],b[k])
    elif isinstance(a,str):assert a==b
    else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=0)
if __name__=='__main__':
    labels=Path('ids.txt').read_text().split()+['90_P_45_45_30_near','114_P_57_57_30_near','114_P_57_57_30_tune','114_P_57_57_50_spectral','113_P_113_0_75_spectral','113_P_113_0_75_adapt','114_P_57_57_50_adapt','114_P_57_57_50_close','114_P_57_57_50_density','114_P_57_57_50_fit']
    out={}
    for k in labels:
        if '--partial' in sys.argv and not Path(f'metrics/{k}.npz').exists():continue
        r=out[k]=result(k)
        if (k in SELECTED or k=='114_P_57_57_30_near') and '--partial' not in sys.argv:
            r['confirmation']=confirmation(k,r)
            print(k,'confirmation',r['confirmation'])
        if '--partial' not in sys.argv and (k.endswith(('_near','_adapt','_close','_density','_fit','_tune')) or int(k.split('_')[0])<=74):
            a=json.loads(Path(f'models/{k}/parity.json').read_text())
            assert a['pass'] and a['n']==8
        print(k,np.round([*r['base'],*r['margin'],r['rhat_base'],*r['layer_minus_base'],r['overlap'],r['rhat_difference']],3))
    if '--partial' not in sys.argv:
        a=json.loads(Path('models/58_P_29_29_30/layer_parity.json').read_text())
        assert a['pass'] and a['n']==8
    path=Path('metrics/report.json')
    if '--write' in sys.argv:path.write_text(json.dumps(out,indent=2,allow_nan=False))
    elif '--partial' not in sys.argv:check(out,json.loads(path.read_text()))
