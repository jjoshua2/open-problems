"""Test whether refitting the basis works across parent states and densities."""
import sys
import json
import subprocess
import numpy as np
from pathlib import Path
from tempfile import TemporaryDirectory
from density import GROUPS, ROOT, OUT, save, setup, check
import basis2
import transfer3
import emit
from paired import compare, describe, pool


def info(pr):
    inst, fixed, factor = setup(pr)
    module = basis2 if pr==38 else transfer3
    return module, fixed, factor, 1e6/inst['n_sites']


def train(pr):
    module, _, factor, scale = info(pr)
    n = len(module.NAMES)
    pair = list(range(len(basis2.P))) if pr==38 else list(range(2,n))
    triples = [len(pair),len(pair)+1] if pr==38 else [0,1]
    parts = dict(full=sorted(pair+triples),pair=pair,triples=triples)
    gram = np.zeros((n,n))
    vals, ens = [], []
    for seed in GROUPS[pr]:
        z = np.load(f'{pr}/{seed}.npz')
        e = z['e'].ravel()
        ens.append(e-e.mean())
        for _,(f,g,_) in module.blocks(factor*z['x'].reshape(-1,42)):
            vals.append(f)
            v = g.reshape(-1,n)*factor
            gram += v.T@v
    e = np.concatenate(ens)
    f = np.vstack(vals)
    mu = f.mean(0)
    df = f-mu
    b = 2*(df.T@e)/len(e)
    metric = gram/len(e)
    h = metric+(4/len(e))*df.T@(e[:,None]*df)
    result = dict(train=GROUPS[pr],features=module.NAMES,models={})
    for name,idx in parts.items():
        d = np.diag(metric)[idx]
        a = np.zeros(n)
        full = h[np.ix_(idx,idx)]
        smallest = np.linalg.eigvalsh(full/np.sqrt(np.outer(d,d))).min()
        ridge = max(.04,.075-smallest) if pr==38 else max(.1,.1-smallest)
        a[idx] = -np.linalg.solve(full+ridge*np.diag(d),b[idx])
        a *= min(1.,.15/np.std(df@a))
        pred = scale*(b@a+.5*a@h@a)
        result['models'][name] = dict(coef=a.tolist(),center=mu@a,sd=np.std(df@a),
                                      min_eigenvalue=smallest,ridge=ridge,quadratic_change=pred)
        print(pr,name,'quadratic prediction',pred,flush=True)
    (ROOT/f'adapt-{pr}.json').write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')
    if pr==38:
        with TemporaryDirectory() as d:
            path = Path(d)/'temporary.py'
            emit.emit('refitted',path,result['models']['full'])
            src = path.read_text()
        base = Path('38/state.py').read_text().replace('def build(instance):','def base_build(instance):')
        suffix = src[src.index('# Frozen refitted correction'):]
        suffix = suffix.replace('40*np.sqrt(21*np.pi)','30*np.sqrt(21*np.pi)')
        suffix = suffix.replace('21_0_40','21_0_30').replace('rs=40','rs=30')
        (ROOT/'adapt30.py').write_text(base.rstrip()+'\n\n'+suffix)
    else:
        subprocess.run([sys.executable,'followup/emit_radial3.py','--adapt'],check=True)


def evaluate(seed):
    pr = seed//10000
    module,fixed,factor,scale = info(pr)
    models = json.loads((ROOT/f'adapt-{pr}.json').read_text())
    assert module.NAMES==models['features'] and seed not in models['train']
    labels = dict(**models['models'],frozen=fixed)
    z = np.load(f'{pr}/{seed}.npz')
    e,g0,x = z['e']*scale, z['g'].reshape(-1,42), z['x'].reshape(-1,42)
    assert seed-10 in GROUPS[pr] and bool(z['one'])==(seed-10==GROUPS[pr][1])
    assert e.shape==(64,1536) and int(z['thin'])==(21 if pr==38 else 14)
    rows = {k:np.empty((len(x),3)) for k in labels}
    for ix,parts in module.blocks(factor*x):
        for key,spec in labels.items():
            u,g,l = basis2.changes(*parts,spec)
            g *= factor
            cost = .5*(g*g).sum(1)
            de = -.5*l*factor**2-(g0[ix]*g).sum(1)-cost
            rows[key][ix] = np.stack([u,scale*cost,scale*de],axis=1)
    variations = {k:v.T.reshape(3,*e.shape) for k,v in rows.items()}
    contrasts = {k:(k,'parent') for k in labels}
    contrasts.update(versus_frozen=('full','frozen'),add_triples=('full','pair'),add_pairs=('full','triples'))
    out = compare(e,variations,contrasts)
    out.update(seed=seed,variant='single' if bool(z['one']) else 'collective',chains=len(e),draws=e.shape[1],
               burn=int(z['burn']),acceptance=float(z['acc']),step=float(z['step']),
               energy=describe(e),logabs=describe(z['logabs']))
    print(seed,out['shifts']['full']['gradient_cost']['delta'],flush=True)
    save(f'adapt-{seed}',out)


if __name__=='__main__':
    for a in sys.argv[1:]:
        if a.startswith('fit-'):
            train(int(a.split('-')[1]))
        elif a.startswith('check-'):
            check(int(a.split('-')[1]),True,adapted=True)
        elif a.startswith('pool-'):
            pr = int(a.split('-')[1])
            seeds = [s+10 for s in GROUPS[pr]]
            runs = [json.loads((OUT/f'adapt-{s}.json').read_text()) for s in seeds]
            save(f'adapt-{pr}',dict(seeds=seeds,draws=2*64*1536,pooled=pool(runs)))
        else:
            evaluate(int(a))
