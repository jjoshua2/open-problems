"""Evaluate fixed alternatives on chains sampled from harmonics.py."""
from pathlib import Path
import sys, json
import numpy as np
from paired import compare, describe, pool
from basis2 import blocks, changes, SCALE, NAMES
from closure import tilt
from scan import BASE

ROOT = Path('followup')
OUT = ROOT/'evidence'
SEEDS = (390260,390261)
PAIRS = dict(versus_parent=('primary','original'),versus_harmonics=('primary','parent'),
             radial_change=('radial','parent'),split_25=('square','radial'),
             add_19=('primary','square'),more_triangles=('broad','primary'),
             broad_total=('broad','original'))


def evaluate(seed):
    assert seed in SEEDS
    fit = json.loads((ROOT/'models.json').read_text())
    assert fit['names']==NAMES and not set(SEEDS).intersection(fit['train'])
    z = np.load(f'39/{seed}.npz')
    x, grad = z['x'].reshape(-1,42),z['g'].reshape(-1,42)
    e = z['e']*SCALE
    assert e.shape==(64,1536)
    rows = {key:[] for key in fit['models']}
    for ix,(f,g,l) in blocks(x):
        base,bg,bl = tilt(x[ix],BASE)
        for k,model in fit['models'].items():
            u,d,lap = changes(f,g,l,model)
            h = d-bg
            cost = .5*np.sum(h*h,axis=1)
            local = -.5*(lap-bl)-np.sum(grad[ix]*h,axis=1)-cost
            rows[k].append(np.column_stack([u-base,SCALE*cost,SCALE*local]))
    var = {key:np.vstack(seq).T.reshape(3,*e.shape) for key,seq in rows.items()}
    var['original'] = (-z['u'],SCALE*z['cost'],-SCALE*z['shift'])
    out = compare(e,var,PAIRS,max_shift=2)
    out.update(seed=seed,variant='single' if bool(z['one']) else 'collective',
               draws=e.shape[1],chains=len(e),burn=int(z['burn']),acceptance=float(z['acc']),
               energy=describe(e),logabs=describe(z['logabs']))
    (OUT/f'nested-{seed}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(seed,{k:round(float(v['gradient_cost']['delta']),5) for k,v in out['shifts'].items()},flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='pool':
            runs = [json.loads((OUT/f'nested-{s}.json').read_text()) for s in SEEDS]
            out = dict(seeds=SEEDS,draws=sum(r['draws']*r['chains'] for r in runs),pooled=pool(runs))
            (OUT/'nested.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
            print(out['pooled']['versus_parent'])
        else:
            evaluate(int(arg))
