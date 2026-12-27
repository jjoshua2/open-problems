# SPDX-License-Identifier: Apache-2.0
"""Known density-ratio bridge, kinetic identity and node-tail forecasts. See nodal.md."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np

from stats31 import combine
from tail_summary import CELLS
from uncertainty import _autocov, _blocks, _motion

KQ = 5.e5 / 31**2  # K times N
S = (15, 30, 60, 120, 240)
NAMES = ['E', 'T', 'B', 'Z', 'p30'] + [f'{name}{s}' for name in 'HD' for s in S] + ['corrected120']
ROOT = Path('motion/data')


def close(a,b,tol=5.e-9):
    np.testing.assert_allclose(a,b,atol=tol,rtol=1.e-12, equal_nan=False)


def load(job, n, model, digest, seed, known, smoke):
    key, cfg = job['key'], job['cfg']
    assert Path(key).name == key
    assert cfg['seed']==seed and seed not in known and cfg['fit']==model and cfg['sha']==digest
    assert cfg['n']==n and cfg['rs']==31 and cfg['c']==3*n
    assert cfg['count']==(64 if smoke else 4096) and cfg['burn']==(128 if smoke else 4096)
    known.add(seed)
    with np.load(Path('work/motion',key+'.npz'),allow_pickle=False) as f:
        meta = json.loads(f['meta'].item())
        assert meta['cfg']==cfg and meta['motion']==job['motion']
        assert _motion(f['x'], key)==job['motion']
        y = f['rows']
    ids = job['motion']['chainIDs']
    assert len(set(ids))==len(ids)==12 and known.isdisjoint(ids)
    known.update(ids)
    assert y.shape==(12,cfg['count'],7 if seed%2 else 4)
    assert y.dtype==np.float64 and np.isfinite(y).all()
    w,e,t,b = y[:,:,:4].transpose(2,0,1)
    x=(t-b)/KQ
    assert x.min() >= 0
    a=1+x/3
    close(w,1/a if seed%2 else np.ones_like(w),1.e-12)
    if seed%2:
        close(y[:,:,4], x/3)
        close(y[:,:,6], x>30)
    for k,v in zip(('E','B','T','hardMass'), (e,b,t,x>30)):
        close(np.average(v,weights=w),job['values'][k][0])
    np.testing.assert_array_equal((x>30).sum(1),job['highCounts'])
    H=[(x>s)*s**1.5 for s in S]
    D=[(x>s)*x*(s**.5/3) for s in S]
    forecast=H[1]+(9./4)*(1-30./120)*(D[1]-H[1])
    vals = np.stack([e,t,b,a,x>30,*H,*D,forecast],axis=-1)
    return vals, dict(key=key,seed=seed,rawCounts=[int((x>s).sum()) for s in S],
                      effectiveW=float(w.mean()**2/np.mean(w*w)),maxX=float(x.max()))


def root(a, weights):
    # All a >= 1. Newton in log Z. Use a bracket even on pathological inputs.
    lo,hi=0.,np.log(a.max())+1.e-12
    z=np.clip(np.log(1/np.sum(weights/a)),lo,hi)
    for _ in range(80):
        u=np.exp(z)/(np.exp(z)+a)
        score=np.sum(weights*u)-.5
        h=np.sum(weights*u*(1-u))
        if abs(score)<3.e-15:
            assert h>1.e-6
            return z,u,h
        if score>0:
            hi=z
        else:
            lo=z
        v=z-score/h
        z=v if lo<v<hi else .5*(lo+hi)
    raise RuntimeError('normalization root not converged')


def estimate(values, full=False, mass=None):
    # Mass per chain, summing to .5 within each source even after deletions.
    if mass is None:
        mass=[np.full(len(v),.5/len(v)) for v in values]
    y=np.concatenate(values, axis=0)
    w=np.concatenate(mass)[:,None]/y.shape[1]
    z,u,h=root(y[:,:,3],w)
    mu=np.einsum('mt,mtk->k',2*w*u,y)
    close(mu[3],np.exp(z))
    close(mu[2],mu[1]-3*KQ*(mu[3]-1))
    if not full:
        return mu
    r=y-mu
    correction=np.einsum('mt,mtk->k',2*w*u*(1-u),r)
    influence=2*u[:,:,None]*r - ((u-.5)/h)[:,:,None]*correction
    close(influence[:,:,2],influence[:,:,1]-3*KQ*influence[:,:,3],3.e-7)
    assert np.isfinite(influence).all()
    return mu,np.split(influence,[len(values[0])]),4*h


def jack(v):
    m=len(v[0])
    assert len(v)==2 and m==len(v[1])
    parts=[]
    for k in (0,1):
        # Keep equal source mass. Remove the entire path, including repeated positions.
        deleted=[]
        for j in range(m):
            a=list(v)
            a[k]=np.delete(v[k],j,axis=0)
            deleted.append(estimate(a))
        diff=np.array(deleted)-np.mean(deleted,axis=0)
        parts.append(np.sqrt((m-1)/m)*diff)
    return np.concatenate(parts)


def pair(v):
    m,t=v[0].shape[:2]
    mu,inf,overlap=estimate(v,True)
    pseudo=jack(v)
    cov=pseudo.T@pseudo
    starts=[[a[k::2] for a in v] for k in (0,1)]
    times=[[a[:,k*t//2:(k+1)*t//2] for a in v] for k in (0,1)]
    ds=estimate(starts[0])-estimate(starts[1])
    dt=estimate(times[0])-estimate(times[1])
    se_s=np.linalg.norm(np.concatenate([jack(s) for s in starts]),axis=0)
    se_t=np.linalg.norm(jack(times[0])-jack(times[1]),axis=0)
    lags=[_autocov(a)[1] for a in inf]
    lagse=.5*np.linalg.norm([a['lagSE'] for a in lags],axis=0)
    sizes=(8,32,128,512,1024,2048)
    blocks={str(b):.5*np.sqrt(sum(_blocks(a,b) for a in inf)/(m*t)) for b in sizes if b*2<=t}
    fields={}
    for k,name in enumerate(NAMES):
        fields[name]=dict(value=[mu[k],np.sqrt(cov[k,k])],start=[ds[k],se_s[k]],
                          time=[dt[k],se_t[k]], lagSE=lagse[k],
                          blocks={b:q[k] for b,q in blocks.items()})
    return dict(stats=fields, overlap=overlap, lagFactors=[r['tau'] for r in lags],
                lagFlags=[r['atLimit'] for r in lags], covariance=cov)


def pool(pairs):
    return {k:combine([(1/len(pairs),p['stats'][k]) for p in pairs]) for k in NAMES}


def study(label, slot, smoke, known):
    n,model,sha=CELLS[label]
    assert hashlib.sha256(Path('day/data',model+'.json').read_bytes()).hexdigest()==sha
    key='tailpair_'+label+('_smoke' if smoke else '')
    src=(ROOT/(key+'.json')).read_bytes()
    file=json.loads(src)
    assert file['modelSHA256']==sha and file['smokeOnly']==smoke
    jobs={j['cfg']['seed']:j for j in file['jobs']}
    reps=1 if smoke else 4
    assert len(jobs)==len(file['jobs'])==reps*4
    pairs={}
    for i in range(reps):
        for t in range(2):
            seed=(59000000 if smoke else 58000000)+slot*10000+i*100+t*10
            assert all(jobs[s]['cfg']['tw']==t and jobs[s]['cfg']['rep']==i for s in (seed,seed+1))
            values,info=zip(*(load(jobs[s],n,model,sha,s,known,smoke) for s in (seed,seed+1)))
            p=pair(values)
            p['sources']=info
            pairs[i,t]=p
            print(label,i,t,'overlap',p['overlap'],flush=True)
    groups={'all':pool(list(pairs.values()))}
    for t in range(2):
        groups['twist1'+str(t)]=pool([v for (i,u),v in pairs.items() if u==t])
    if not smoke:
        groups['train']=pool([v for (i,t),v in pairs.items() if i<2])
        groups['test']=pool([v for (i,t),v in pairs.items() if i>=2])
    return dict(source=key,sourceSHA256=hashlib.sha256(src).hexdigest(),groups=groups,
                pairs={f'r{i}t1{t}':p for (i,t),p in pairs.items()})


def forecasts(cells):
    out=[]
    for label,v in cells.items():
        modes=[(label,1.)]
        if label=='refit64':
            modes+=[('refit128',1./np.sqrt(2)),('refit128',1.)]
        for target,scale in modes:
            hold=cells[target]['groups']['test']['H120']
            for formula in ('H30','corrected120'):
                prediction=v['groups']['train'][formula]
                delta=combine([(1.,hold),(-scale,prediction)])
                out.append(dict(source=label,target=target,scale=scale,formula=formula,
                                observed=hold['value'],prediction=np.array(prediction['value'])*scale,
                                residual=delta))
    return out


def checks():
    # p gives equal mass to two sites, g gives 1:3. Z=2. Physical mean of x is 3.
    y=[]
    for x in ([0,6,0,6],[0,6,6,6]):
        x=np.asarray(x,dtype=float)
        k=KQ*x
        y.append(np.stack([x,k+1,np.ones(4),1+x/3],axis=-1)[:,None,:])
    val,inf,overlap=estimate(y,True)
    close(val,[3,3*KQ+1,1,2])
    weights=np.ones((2,4))/8
    perturb=np.zeros_like(weights)
    perturb[1,0],perturb[1,2]=1.,-1.
    h=1.e-5
    num=(estimate(y,mass=weights+h*perturb)-estimate(y,mass=weights-h*perturb))/(2*h)
    close(num,inf[1][0,0]-inf[1][2,0],1.e-5)
    for s in (30.,60.):
        H,D=2*(1+1/s),2*(1+5/(9*s))
        close(H+9/4*(1-s/120)*(D-H),2*(1+1/120))
    return dict(toy=val,overlap=overlap,derivative=num)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--smoke',action='store_true')
    parser.add_argument('--test',action='store_true')
    args=parser.parse_args()
    assert __debug__
    start=time.monotonic()
    test=checks()
    if args.test:
        print(test)
        return
    known=set()
    cells={label:study(label,i,args.smoke,known) for i,label in enumerate(CELLS)}
    out=dict(controls=test,fields=NAMES,smokeOnly=args.smoke,cells=cells,
             forecasts=[] if args.smoke else forecasts(cells),
             seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    if not args.smoke:
        with open('flex24/data/nodal.json','x') as f:
            json.dump(out,f,allow_nan=False,default=lambda x:x.tolist(),separators=(',',':'))
            f.write('\n')
    print("Passed",args)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    main()
