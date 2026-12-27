"""Test a single reciprocal band at matched amplitudes, with paired method differences."""
import sys
from pathlib import Path
import json
import numpy as np
from paired import compare, describe, pool, ratio
from transfer3 import SCALE, OUT, MODEL, NAMES, blocks

SEEDS = [510290,510291,510292,510293]
PAIRS = dict(total=('full','parent'),deletion=('full','deleted'),
             primary=('opposite','zero'),like=('like','zero'),
             like_reversed=('like_r','zero'),opposite_reversed=('opposite_r','zero'),
             versus_like=('opposite','like'),versus_like_reversed=('opposite','like_r'))


def variants():
    fit = json.loads(MODEL.read_text())
    mu = np.asarray(json.loads((OUT/'train-centers.json').read_text())['mean'])
    a = np.array(fit['models']['both']['coef'])
    ci,si = [NAMES.index(ch+'K10') for ch in ('charge','spin')]
    c,s = a[ci],a[si]
    d = (c-s)/2
    values = dict(full=(c,s), deleted=((c+s)/2,(c+s)/2), zero=(0.,0.),
                  opposite=(d,-d),like=(d,d),like_r=(-d,-d),opposite_r=(-d,d))
    coef = np.tile(a,(len(values),1))
    coef[:,[ci,si]] = list(values.values())
    assert not set(SEEDS).intersection(fit['train']+fit['exploratory'])
    return list(values),coef,mu


def evaluate(seed,path):
    assert seed in SEEDS
    z = np.load(path)
    e = z['e']*SCALE
    assert e.shape==(96,2048) and int(z['thin'])==14 and bool(z['one'])==(seed>=510292)
    names,a,mu = variants()
    x,g0 = z['x'].reshape(-1,42),z['g'].reshape(-1,42)
    rows = np.empty((len(x),len(names),3))
    for ix,(f,g,lap) in blocks(x):
        u = np.tanh((f-mu)@a.T)
        d = 1-u*u
        v = g@a.T
        norm = (v*v).sum(1)
        cost = .5*d*d*norm
        de = -d*((g0[ix,:,None]*v).sum(1)+.5*(lap@a.T)-u*norm)-cost
        rows[ix] = np.stack((u,SCALE*cost,SCALE*de),2)
    var = {k:rows[:,i].T.reshape(3,*e.shape) for i,k in enumerate(names)}
    out = compare(e,var,PAIRS)
    # The estimators share both the parent trajectory and the ratio denominator.
    # Their difference is itself a ratio for each model, with zero population mean.
    diffs = {'parent':(0.,np.zeros_like(e))}
    for k,(u,cost,de) in var.items():
        diffs[k] = ratio(np.exp(2*u),de-cost)[:2]
    for key,(left,right) in PAIRS.items():
        diff = diffs[left][0]-diffs[right][0]
        infl = diffs[left][1]-diffs[right][1]
        q = out['shifts'][key]
        np.testing.assert_allclose(diff,q['local']['delta']-q['gradient_cost']['delta'],atol=1e-10)
        q['method_difference'] = dict(delta=diff,se=infl.mean(1).std(ddof=1)/np.sqrt(len(e)))
    out.update(seed=seed,variant='single' if bool(z['one']) else 'collective',
               chains=len(e),draws=e.shape[1],burn=int(z['burn']),acceptance=float(z['acc']),
               step=float(z['step']),energy=describe(e),logabs=describe(z['logabs']))
    (OUT/f'matched-{seed}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(seed,{k:round(float(v['gradient_cost']['delta']),5) for k,v in out['shifts'].items()})


if __name__=='__main__':
    if sys.argv[1]=='pool':
        runs = [json.loads((OUT/f'matched-{s}.json').read_text()) for s in SEEDS]
        out = dict(seeds=SEEDS,draws=sum(r['draws']*r['chains'] for r in runs),
                   pooled=pool(runs),collective=pool(runs[:2]),single=pool(runs[2:]))
        (OUT/'matched.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    else:
        evaluate(int(sys.argv[1]),sys.argv[2])
