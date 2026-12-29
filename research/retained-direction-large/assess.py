"""Chain jackknife, tails and checks for frozen spin candidates. Keep every sample."""
from pathlib import Path
import json
import numpy as np

def jk(v):
    return [float(v[0]),float(np.sqrt(len(v)-2)*v[1:].std())]

def block(x):
    z=x.mean(1)
    return np.r_[z.mean(),(z.sum()-z)/(len(z)-1)]

def tail(x):
    s=np.sort(abs(x.ravel()-np.median(x)))[::-1]
    def fit(k):
        return 1/np.log(s[:k]/s[k]).mean()
    return dict(hill_sqrt=fit(int(np.sqrt(len(s)))),hill_1pct=fit(len(s)//100),
                max_share=((x-x.mean())**2).max()/((x-x.mean())**2).sum())

def estimate(x,y):
    w=x*x
    h=x*y
    v=block(h)/block(w)
    # Influence on the ratio, in per-site units. Do not use the guide's local energy.
    inf=(h-v[0]*w)/w.mean()
    return v,inf,dict(energy=jk(v),tail=tail(inf),ess_weight=w.mean()**2/np.mean(w**2),
                      chain_means=(h.mean(1)/w.mean(1)).tolist(),
                      chain_weights=w.mean(1).tolist())

def run(n):
    fit=json.load(open(f'fit-{n}.json'))['fits']
    out=dict(direct=[],bridge=[],half=[])
    for f in sorted(Path('sp').glob(f'direct{n}-*.npz')):
        raw=np.load(f)
        meta=json.loads(str(raw['info']))
        e=raw['o'][...,4]/n
        out['direct'].append(dict(info=meta,energy=jk(block(e)),tail=tail(e),chain_means=e.mean(1).tolist()))
    paths = list(Path('sp').glob(f'bridge{n}-*.npz')) + list(Path('sp').glob(f'half{n}-*.npz'))
    for f in sorted(paths):
        half=f.name.startswith('half')
        raw=np.load(f)
        meta=json.loads(str(raw['info']))
        x,y=raw['X'],raw['Y']/n
        ps,pe,parent=estimate(x[...,0],y[...,0])
        result=dict(info=meta,parent=parent,steps=[])
        for i in range(6):
            step={}
            arms={}
            for k in ('history','reset'):
                c=np.array(fit[k][i]['coef'])
                if half:
                    c *= .5
                    c[0] += .5
                v,u,data=estimate(x@c,y@c)
                step[k]=dict(**data,vs_parent=jk(v-ps),delta_tail=tail(u-pe))
                arms[k]=v
            step['history_minus_reset']=jk(arms['history']-arms['reset'])
            result['steps'].append(step)
        out['half' if half else 'bridge'].append(result)
        print(f.name,'parent',jk(ps),'frozen',step['history']['energy'],'effect',step['history']['vs_parent'],
              'history-reset',step['history_minus_reset'],'tails',step['history']['tail'],step['history']['delta_tail'])
    Path(f'confirm-{n}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    run(64)
    run(96)
