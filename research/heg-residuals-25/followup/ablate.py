"""Run in heg-residuals-25 with . and the pinned verifier on PYTHONPATH."""
import json
import sys
from pathlib import Path
import numpy as np
import closure3
from paired import describe, compare, pool

DEST = Path('followup/evidence')
DEST.mkdir(exist_ok=True)
SPEC = json.loads(Path('closure3-frozen.json').read_text())
TRAIN = [510253,510254]
OLD = [510251,510255,510256,510257]
FRESH = [510260,510261,510262,510263]
TERMS = dict(c466=[1,0,0], c888=[0,1,0], spin=[0,0,1], charge=[1,1,0], full=[1,1,1])
PAIRS = {**{k:(k,'parent') for k in TERMS}, 'add_spin':('full','charge'),
         'add_c888':('charge','c466'), 'add_c466':('charge','c888')}
COEF = np.array(list(TERMS.values()))*np.array(SPEC['coefficients'])
SCALE = 1e6/14

def save(name, obj):
    (DEST/f'{name}.json').write_text(json.dumps(obj,allow_nan=False,indent=2)+'\n')


def centers():
    assert SPEC['fit']==TRAIN and SPEC['features']==closure3.names
    features = []
    for seed in TRAIN:
        x = np.load(f'51/{seed}.npz')['x'].reshape(-1,42)
        features += [closure3.columns(x[i:i+256])[0] for i in range(0,len(x),256)]
    mu = np.vstack(features).mean(0)
    np.testing.assert_allclose(COEF[-1]@mu, SPEC['center'], rtol=0, atol=2e-14)
    save('subsets',dict(centers=mu.tolist(), masks=TERMS, fit=TRAIN, pilot=OLD, fresh=FRESH))
    return mu


def components(x, grad, mu):
    f,g,lap = closure3.columns(x)
    u = np.tanh((f-mu)@COEF.T)
    d = 1-u*u
    dg = np.einsum('nik,mi->nmk',g,COEF)
    norm = np.sum(dg*dg,2)
    cost = .5*d*d*norm
    local = -d*(np.einsum('nk,nmk->nm',grad,dg)+.5*lap@COEF.T-u*norm)-cost
    return np.stack((u,SCALE*cost,SCALE*local),axis=-1)


def evaluate(seed, mu):
    z = np.load(f'51/{seed}.npz')
    x,grad,e = z['x'].reshape(-1,42),z['g'].reshape(-1,42),z['e']*SCALE
    if seed in FRESH:
        assert e.shape==(64,1536) and int(z['burn'])>= (28000 if seed>=510262 else 2000)
    data = np.concatenate([components(x[i:i+256],grad[i:i+256],mu) for i in range(0,len(x),256)])
    variations = {key: data[:,j,:].T.reshape(3,*e.shape) for j,key in enumerate(TERMS)}
    out = compare(e, variations, PAIRS)
    out.update(seed=seed, variant='single' if seed in (510255,510262,510263) else 'collective',
               chains=len(e), draws=e.shape[1], burn=int(z['burn']), step=float(z['step']),
               acceptance=float(z['acc']), energy=describe(e), logabs=describe(z['logabs']))
    if seed in OLD:
        # Reproduce published point estimates and chain errors from the full correction.
        prev = json.loads(Path(f'evidence/{seed}-closure.json').read_text())
        for k,v in [('dirichlet','gradient_cost'), ('direct','local')]:
            for field in ['delta','se']:
                np.testing.assert_allclose(out['shifts']['full'][v][field],prev[k][field],rtol=0,atol=1e-9)
    save(seed,out)
    print(seed, {k:round(v['gradient_cost']['delta'],5) for k,v in out['shifts'].items()},flush=True)
    return out


def combine(tag,seeds):
    runs = [json.loads((DEST/f'{s}.json').read_text()) for s in seeds]
    combined = dict(seeds=seeds, draws=sum(r['draws']*r['chains'] for r in runs),
                    pooled=pool(runs,by_draws=tag=='pilot'))
    if tag=='fresh':
        for v in ('collective','single'):
            combined[v]=pool([r for r in runs if r['variant']==v])
    save(tag,combined)
    print(tag, {k:(round(v['gradient_cost']['delta'],5),round(v['gradient_cost']['se'],5))
                for k,v in combined['pooled'].items()},flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='train':
            centers()
        elif arg in ('pilot','fresh'):
            combine(arg, OLD if arg=='pilot' else FRESH)
        else:
            evaluate(int(arg),np.array(json.loads((DEST/'subsets.json').read_text())['centers']))
