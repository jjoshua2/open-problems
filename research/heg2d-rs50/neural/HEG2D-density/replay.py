# SPDX-License-Identifier: Apache-2.0
"""Replay paired energy comparisons and infer the effective time from the pair term."""
import json,sys
from pathlib import Path
import numpy as np
names=['fit','scaled','bare','fixedTime','noSquare','narrow']

def error(z,loo):
    def sem(x):
        return np.std(x,ddof=1)/np.sqrt(x.size)
    return max(31*sem(loo),*(sem(z.reshape(-1,k).mean(1)) for k in (10,20,40,80) if k<=z.shape[1]))
def measure(y,e):
    w=np.exp(y-y.max())
    w/=w.sum()
    mu=(w*e).sum()
    return (mu,w*w.size*(e-mu),(mu-(w*e).sum(1))/(1-w.sum(1)),1/(w.size*(w*w).sum()),w.max())
def compare(a,b):
    z=a[1]-b[1]
    return [float(a[0]-b[0]),float(error(z,a[2]-b[2]))]
def run(path):
    d=np.load(path)
    t=float(d['tau'])
    z=d['series']
    assert z.shape==(32,80,15) and np.isfinite(z).all()
    m={name:measure(z[:,:,3+i],z[:,:,9+i]) for i,name in enumerate(names)}
    m['base']=measure(np.zeros_like(z[:,:,0]),z[:,:,0])
    a=z[:,:,1]-z[:,:,1].mean()
    b=z[:,:,2]-z[:,:,2].mean()
    est=-(a*b).sum()/(b*b).sum()
    jack=[]
    for i in range(32):
        x,y=[np.delete(p,i,0) for p in (a,b)]
        jack.append(-np.mean((x-x.mean())*(y-y.mean()))/y.var())
    out=dict(seed=int(d['seed']),checkpoint=str(d['sha']),tau=t,regression=[float(est),float(31*np.std(jack,ddof=1)/np.sqrt(32))],
             correlation=float(np.corrcoef(-a.ravel(),b.ravel())[0,1]),overlap={k:float(m[k][3]) for k in names},
             peak={k:float(m[k][4]) for k in names})
    for key in names:out[key+'_minus_base']=compare(m[key],m['base'])
    for key in names:
        if key!='scaled':out['scaled_minus_'+key]=compare(m['scaled'],m[key])
    return out
if __name__=='__main__':
    data={p.stem:run(p) for p in sorted(Path('series').glob('*.npz'))}
    assert len(data)==5
    for s,r in data.items():
        print(s,'tau %.2f vs %.2f(%.2f) r=%.3f'%(r['tau'],*r['regression'],r['correlation']))
        for k in ['fit_minus_base','scaled_minus_base','scaled_minus_fit','scaled_minus_fixedTime','scaled_minus_noSquare','scaled_minus_bare','scaled_minus_narrow']:
            print(k,'%+.3f ± %.3f'%tuple(r[k]),end='  ')
        print('ESS',round(r['overlap']['scaled'],3))
    p=Path('summary.json')
    if '--write' in sys.argv:
        p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    else:
        def validate(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:validate(a[k],b[k])
            elif isinstance(a,str):assert a==b
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=0)
        validate(data,json.loads(p.read_text()))
