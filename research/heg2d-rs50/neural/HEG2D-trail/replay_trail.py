# SPDX-License-Identifier: Apache-2.0
"""Replay from saved series. Only NumPy and SciPy required."""
import json,sys
import numpy as np
from pathlib import Path
from scipy.stats import rankdata
from scipy.special import ndtri

root = Path(__file__).resolve().parent/'path'
seeds = [646311,646312,646313,646314]

def split(v):
    def calc(x):
        z = ndtri((rankdata(x).reshape(48,200)-.375)/(x.size+.25))
        return float(np.sqrt(199/200+z.mean(1).var(ddof=1)/z.var(1,ddof=1).mean()))
    return max(calc(v),calc(np.abs(v-np.median(v))))

def sem(a):
    return float(np.std(a,ddof=1)/np.sqrt(len(a)))

def combine(rows):
    x,s = np.array(rows).T
    return [float(x.mean()),float(max(np.linalg.norm(s)/len(s),sem(x)))]

def pool(rows):
    cp = [combine(rows[::2]),combine(rows[1::2])]
    return dict(checkpoints=cp, pooled=combine(cp), runs=rows)

def moment(y,q):
    w = np.exp(y[:,:,0]-y[:,:,0].max())
    w /= w.mean()
    e = y[:,:,1]
    m = (w*e).mean()
    z = w*(e-m)-q+np.mean(q)
    loo = (m*w.size-(w*e).sum(1))/(w.size-w.sum(1))-(q.sum()-q.sum(1))/(23*400)
    halves = [(w[:,sl]*e[:,sl]).mean()/w[:,sl].mean()-q[:,sl].mean() for sl in [slice(200),slice(200,None)]]
    return np.r_[m-q.mean(),halves],z,loo,1/(w*w).mean()

def contrasts(keys):
    for k in keys:
        yield k,None if k=='base' else 'base'
    for key in ['historical']+[f't{2*n}n{n*m}' for n in (1,2,3) for m in (1,2,4)]:
        for a,b in [('linear','quadratic'),('trap','linear'),('left','linear'),('end','linear'),
                    ('left','divided'),('left','leftquad'),('two','linear'),('light','two'),('four','two')]:
            if key+'_'+a in keys: yield key+'_'+a,key+'_'+b
    for n in (1,2,3):
        for k in ['linear','trap','left']:
            yield f't{2*n}n{4*n}_{k}',f't{2*n}n{n}_{k}'
    yield 'prior','historical_linear'
    yield 'prior','t4n4_two'
    if 'full1' in keys:
        for n in range(1,7):
            yield 'reduced'+str(n),'full'+str(n)
            if n>1: yield 'reduced'+str(n),'reduced'+str(n-1)
            yield 'reduced'+str(n),'prior'
            yield 'full'+str(n),'prior'
            yield 'full'+str(n),'historical_linear'
            yield 'reduced'+str(n),'historical_linear'
            if n>1: yield 'full'+str(n),'full'+str(n-1)

def evaluate(s,adjust):
    z = np.load(root/f'series{s}.npz')
    names = z['names'].tolist()
    y,q = z['y'],z['q']
    assert y.shape==(24,400,len(names),2) and q.shape==y.shape[:3]
    assert abs(y[:,:,0,0]).max()<1.e-9
    data = {k:moment(y[:,:,j,:],q[:,:,j] if adjust else np.zeros((24,400))) for j,k in enumerate(names)}
    if adjust:
        with np.load(root/'sensitivity.npz') as u:
            corrections = dict(zip(u['names'].tolist(),u[str(s)].transpose(2,0,1)))
    long = dict(np.load(root/f'long{s}.npz'))
    np.testing.assert_array_equal(y[:,:,0,:],long.pop('base'))
    for n in (1,2,3):
        np.testing.assert_allclose(y[:,:,names.index(f't{2*n}n{n}_linear'),:],long[f'full{n}'],rtol=0,atol=1.e-8)
    data.update({k:moment(a,corrections[k] if adjust else np.zeros((24,400))) for k,a in long.items()})
    raw = np.load(root/f'{s}.npz')
    assert raw['base']==(310052 if s%2 else 685120)
    diag = dict(energy=split(data['base'][1]),density=split(raw['extra']))
    result = {}
    for a,b in contrasts(data):
        label = a if b in ('base',None) else a+'-'+b
        m,v,loo = data[a][:3] if b is None else [x-y for x,y in zip(data[a][:3],data[b][:3])]
        se = max(sem(v.mean(1)),23*sem(loo),*(sem(v.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
        result[label] = dict(value=[m[0],se],halves=m[1:].tolist(),loo=[loo.min(),loo.max()])
        if label in ('prior','historical_linear','historical_linear-historical_quadratic',
                     't4n4_trap-t4n4_linear','reduced5','full5','full6','t4n4_linear-t4n4_quadratic'):
            diag[label] = split(v)
    if 'full1' in data:
        # Measure bending without fitting a polynomial or a minimum.
        for arm in ('full','reduced'):
            for n in range(1,6):
                keys = [arm+str(n-1) if n>1 else 'base',arm+str(n),arm+str(n+1)]
                m,v,loo = [x-2*y+z for x,y,z in zip(*(data[k][:3] for k in keys))]
                se = max(sem(v.mean(1)),23*sem(loo),*(sem(v.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
                result[arm+str(n)+'_bend'] = dict(value=[m[0],se],halves=m[1:].tolist(),loo=[loo.min(),loo.max()])
    return dict(results=result,rhat=diag,overlap={k:r[3] for k,r in data.items()},
                acceptance=raw['rates'].mean(0).tolist())

def replay():
    output = {}
    for name,adj in [('raw',False),('controlled',True)]:
        rows = [evaluate(s,adj) for s in seeds]
        out = {k:pool([r['results'][k]['value'] for r in rows]) for k in rows[0]['results']}
        output[name] = dict(total=out, runs=dict(zip(map(str,seeds),rows)))
        for k in ['base','prior','historical_linear','historical_linear-historical_quadratic',
                  't4n4_trap-t4n4_linear','t4n4_two-t4n4_linear','reduced5']:
            if k in out: print(name,k,np.round(out[k]['pooled'],5))
    # Earlier six are development runs. Only combine identical frozen arms.
    folder = root.parent.parent/'HEG2D-order'/'order'
    if not folder.exists(): folder = Path('order')
    prior = json.loads((folder/'summary.json').read_text())
    dev = {**prior['direct'], **prior['validation']}
    output['combined'] = {}
    for key,tag in [('prior','next_compact'),('historical_linear','repeat_linear'),
                    ('historical_linear-historical_quadratic','repeat_linear-repeat_reuse'),
                    ('historical_linear-prior','repeat_linear-next_compact')]:
        rows = [dev[str(s)]['results'][tag]['value'] for s in [644931,644932,645051,645052,645181,645182]]
        if key=='historical_linear-prior':
            rows += [[-m,se] for m,se in output['raw']['total']['prior-historical_linear']['runs']]
        else:
            rows += output['raw']['total'][key]['runs']
        out = pool(rows)
        out['omit_one_run'] = [float(np.delete(np.array(rows)[:,0],i).mean()) for i in range(len(rows))]
        output['combined'][key] = out
        print('all ten',key,np.round(out['pooled'],5))
    track = {}
    for s in [644931,644932,645051,645052,645181,645182]:
        arms = dict(np.load(root/f'long{s}.npz'))
        for k,y in arms.items():
            if k=='base': continue
            a,b = [moment(t,np.zeros((24,400))) for t in (y,arms['base'])]
            m,v,loo = [p-q for p,q in zip(a[:3],b[:3])]
            err = max(sem(v.mean(1)),23*sem(loo),*(sem(v.reshape(-1,r).mean(1)) for r in (20,50,100,200)))
            track.setdefault(k,[]).append([m[0],err])
    output['sweep'] = {k:dict(development=pool(r),combined=pool(r+output['raw']['total'][k]['runs'])) for k,r in track.items()}
    return output

def check(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a: check(a[k],b[k])
    else: np.testing.assert_allclose(a,b,rtol=0,atol=1.e-8)

if __name__=='__main__':
    results = replay()
    target = root/'report.json'
    if '--write' in sys.argv:
        with target.open('x') as f: json.dump(results,f,indent=2,allow_nan=False)
    else: check(results,json.loads(target.read_text()))
