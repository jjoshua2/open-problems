"""Independent two-sampler confirmation. Resolve P_charge ± P_spin before the common cap."""
from pathlib import Path
import json
import sys
import numpy as np
from paired import compare, describe, pool
from transfer3 import TRAIN, TEST, SCALE, MODEL, OUT, NAMES, P, blocks

SEEDS = [510270,510271]
PAIRS = dict(total=('both','parent'),extra=('both','frozen'),spin_power=('both','charge'),
             K10_unlike=('both','no_unlike'),K10_like=('both','no_like'),
             band_unlike=('both','no_band_unlike'),band_like=('both','no_band_like'))


def masks():
    fit = json.loads(MODEL.read_text())
    assert NAMES==fit['features'] and not set(SEEDS).intersection(fit['train']+TEST)
    weights = {k:np.array(fit['models'][k]['coef']) for k in ['both','frozen','charge']}
    mean = {}
    # Center each removed piece at its training mean to isolate the effect in tanh.
    # These means are calculated below using the old training data only.
    for broad in (False,True):
        for channel in ('unlike','like'):
            a = weights['both'].copy()
            for k in P:
                if k=='K10' or (broad and k.startswith('K')):
                    i,j = NAMES.index('charge'+k),NAMES.index('spin'+k)
                    avg,diff = .5*(a[i]+a[j]),.5*(a[i]-a[j])
                    # Removing unlike-spin pairs makes both coefficients equal.
                    a[i],a[j] = (avg,avg) if channel=='unlike' else (diff,-diff)
            weights['no_'+('band_' if broad else '')+channel] = a
    for k in ('both','frozen','charge'):
        mean[k] = fit['models'][k]['center']
    mu = np.array(json.loads((OUT/'train-centers.json').read_text())['mean'])
    np.testing.assert_allclose(weights['both']@mu,mean['both'],rtol=0,atol=1e-13)
    for k,a in weights.items():
        if k not in mean:
            mean[k] = float(a@mu)
    return weights,mean


def centers():
    data = []
    for seed in TRAIN:
        x = np.load(f'51/{seed}.npz')['x'].reshape(-1,42)
        data.extend(f for _,(f,_,_) in blocks(x))
    values = dict(seeds=TRAIN,mean=np.vstack(data).mean(0).tolist())
    (OUT/'train-centers.json').write_text(json.dumps(values,indent=2)+'\n')


def evaluate(seed):
    assert seed in SEEDS
    weights,mean = masks()
    z = np.load(f'51/{seed}.npz')
    x,g0,e = z['x'].reshape(-1,42),z['g'].reshape(-1,42),z['e']*SCALE
    assert e.shape==(64,1536)
    rows = {k:[] for k in weights}
    for ix,(f,g,l) in blocks(x):
        for k,a in weights.items():
            u = np.tanh(f@a-mean[k])
            d = 1-u*u
            v = g@a
            cost = .5*d*d*(v*v).sum(1)
            de = -d*((g0[ix]*v).sum(1)+.5*l@a-u*(v*v).sum(1))-cost
            rows[k].append(np.column_stack((u,SCALE*cost,SCALE*de)))
    var = {k:np.vstack(v).T.reshape(3,*e.shape) for k,v in rows.items()}
    r = compare(e,var,PAIRS)
    r.update(seed=seed,variant='single' if bool(z['one']) else 'collective',
             draws=e.shape[1],chains=len(e),burn=int(z['burn']),acceptance=float(z['acc']),
             step=float(z['step']),energy=describe(e),logabs=describe(z['logabs']))
    (OUT/f'unlike-{seed}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(seed,{k:round(float(v['gradient_cost']['delta']),5) for k,v in r['shifts'].items()},flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='centers':
            centers()
        elif arg=='pool':
            runs = [json.loads((OUT/f'unlike-{s}.json').read_text()) for s in SEEDS]
            result = dict(seeds=SEEDS,pooled=pool(runs))
            (OUT/'unlike.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        else:
            evaluate(int(arg))
