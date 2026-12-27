"""Frozen-r_s scaling of the pinned minus Haar projected trial energy.

Use direct pinned observations. The signed projection denominator correlates
with the common pointwise potential. Keep the covariance in every error.
"""
import argparse
from pathlib import Path
import json
import resource
import time
import numpy as np
from stats31 import summarize, ratio_rows, combine
from direct import key, digest


def ring():
    a = 0.25
    x = 2*np.pi*np.arange(16)/16
    f = 1+a*(np.cos(2*x[:,None])+np.cos(2*x))
    v = np.cos(2*(x[:,None]-x))
    def haar(h):
        return np.mean([np.roll(h,(i,i),axis=(0,1)) for i in range(len(x))],0)
    pf = haar(f)
    np.testing.assert_allclose(pf,1.,atol=1e-15)
    np.testing.assert_allclose(haar(v*f),v*pf,atol=32*np.finfo(float).eps,rtol=0)
    pin = np.sum(f*f*v)/np.sum(f*f)
    projected = np.sum(pf*pf*v)/np.sum(pf*pf)
    exact = .5*a*a/(1+a*a)
    np.testing.assert_allclose([pin,projected],[exact,0.],atol=1e-15)
    return dict(a=a,pinV=pin,projectedV=projected,exactGapV=exact)


def job(n,rs,stage,tw):
    k = key('C',n,rs,stage,tw)
    meta = json.loads(Path('motion/data',k+'.json').read_text())
    c = meta['cfg']
    assert meta['status']=='complete' and c['sha']==digest(c['fit'])
    assert (c['n'],c['rs'],c['tw'],c['name'])==(n,rs,tw,k)
    with np.load('work/day/'+k+'.npz',allow_pickle=False) as f:
        y = f['rows']
    with np.load('work/grid/shift'+k+'.npz',allow_pickle=False) as f:
        z = f['rows']
    assert y.dtype==z.dtype==np.float64 and y.shape==z.shape==(c['chains'],c['count'],8)
    np.testing.assert_array_equal(y[:,:,4:],z[:,:,4:])
    assert np.abs(z[:,:,0]).max()<=1/.35+1e-10
    w,e,t = y[:,:,:3].transpose(2,0,1)
    a,h,u = z[:,:,:3].transpose(2,0,1)
    v = e-t
    np.testing.assert_allclose(h-u,v,rtol=0.,atol=1.e-7)
    pin = y[:,:,4]
    one = np.ones_like(pin)
    items = {s:ratio_rows(value,wt) for s,value,wt in [
        ('ep',pin,one),('vp',v,one),('ec',e,w),('vc',v,w),('eb',h,a),('vb',v,a)]}
    forms = {}
    for j in ('c','b'):
        forms[j+'E']={'ep':1.,'e'+j:-1.}
        forms[j+'V']={'vp':1.,'v'+j:-1.}
        forms[j+'K']={**forms[j+'E'],'vp':-1.,'v'+j:1.}
    forms['Vdifference']={'vc':1.,'vb':-1.}
    out=summarize(items,forms)
    if c['jitter']==0.:
        # Separate the two MALA step sizes as in readout.py.
        m=c['chains']
        index=np.arange(m).reshape(-1,2,2).transpose(0,2,1).ravel()
        steps=summarize({s:x[index] for s,x in items.items()},forms)
        for label,entry in out['stats'].items():
            entry['steps']=steps['stats'][label]['start']
    for j,wt in (('c',w),('b',a)):
        delta=out['stats'][j+'V']['value'][0]
        centered=-np.mean((wt-wt.mean())*(v-v.mean()))/wt.mean()
        np.testing.assert_allclose(delta,centered,rtol=0,atol=1.e-7)
        for q in ('E','V','K'):
            out['stats'][j+q]['maxBlockSE']=max(out['stats'][j+q]['blocks'].values())
    return dict(key=k,model=c['sha'],seed=c['seed'],shiftSeed=meta['shiftSeed'],
                weights={s:out['weights'][s] for s in ('ec','eb')},stats=out['stats'])


def panel(n,r,stages):
    rows=[job(n,r,i,t) for i in stages for t in (0,1)]
    assert len({x['model'] for x in rows})==1
    assert len({x['seed'] for x in rows})==len(rows)
    def pool(batch):
        return {k:combine([(1/len(batch),a['stats'][k]) for a in batch])
                for k in batch[0]['stats']}
    allrows=pool(rows)
    for j in 'cb':
        # These three delete-one SEs share every deletion. Inferred covariance is exact.
        E,V,K=(allrows[j+l]['value'] for l in 'EVK')
        np.testing.assert_allclose(E[0],V[0]+K[0],rtol=0,atol=1.e-7)
        cov=(E[1]**2-V[1]**2-K[1]**2)/2
        assert abs(cov)<=V[1]*K[1]+1.e-10
        g=allrows[j+'E']
        g['KVcovariance']=cov
        g['frozen']={}
        for target in (30,31,32,33,60):
            a=r/target
            se=np.sqrt((a*a*K[1])**2+(a*V[1])**2+2*a**3*cov)
            g['frozen'][str(target)]={'gain':[a*a*K[0]+a*V[0],se],
                'excessOverKineticOnly':[(a-a*a)*V[0],abs(a-a*a)*V[1]]}
            if r==target:
                np.testing.assert_allclose(g['frozen'][str(target)]['gain'],E,atol=1.e-7)
    print(n,r,stages[0],*[f"{j} {allrows[j]['value'][0]:.4f} +/- {allrows[j]['value'][1]:.4f}"
                            for j in ('cE','cV','bE','bV')],flush=True)
    return dict(n=n,rs=r,stages=stages,all=allrows,
                twists={str(10+t):pool(rows[t::2]) for t in (0,1)},jobs=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panel',action='store_true',help='also run all R0/R1 cells')
    p.add_argument('--out',default='motion/data/translationTransfer.json')
    a=p.parse_args()
    path=Path(a.out)
    assert not path.exists(),path
    t=time.monotonic()
    out=dict(control=ring(),cross=panel(128,31,['X'+str(i) for i in range(6)]))
    if a.panel:
        out['refit']=[panel(n,r,['R0','R1']) for n in (64,128) for r in range(30,34)]
    out.update(seconds=time.monotonic()-t,peakKiB=resource.getrusage(0).ru_maxrss)
    with path.open('x') as f:
        json.dump(out,f,allow_nan=False,default=lambda x:x.tolist(),separators=(',',':'))
        f.write('\n')
