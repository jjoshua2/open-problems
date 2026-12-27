"""Exploratory transfer of the wider radial basis to 3D. Keep all validation seeds out of fitting."""
import json
import sys
from itertools import product
from pathlib import Path
import numpy as np
from closure3 import columns, L
from paired import compare, pool

OUT = Path('followup/evidence')
N = 14
SCALE = 1e6/N
TRAIN = [510253,510254,510251,510255,510256,510257]
TEST = [510260,510261,510262,510263]
Q = np.array([v for v in product(range(-6,7),repeat=3)
              if v>(0,0,0) and sum(x*x for x in v)<36])
K = Q*(2*np.pi/L)
K2 = (K*K).sum(1)
M = (Q*Q).sum(1)
LOW = np.sort(abs(Q),axis=1)
P = {}
for h in LOW[M<=13]:
    P[''.join(map(str,h))] = (LOW==h).all(1).astype(float)
for j in range(7,12):
    P['K'+str(j)] = (M>13)*np.maximum(0,1-abs(2*np.sqrt(M)-j))
A = np.column_stack([v/v.sum() for v in P.values()])
NAMES = ['c466','c888']+['charge'+q for q in P]+['spin'+q for q in P]
MODEL = Path('followup/transfer3.json')


def features(x):
    # Analytic derivatives in bohr, including both like and unlike spin.
    pos = x.reshape(-1,14,3)
    f,g,l = columns(x)
    fs,gg,ll = [f[:,:2]],[g[:,:2].transpose(0,2,1)],[l[:,:2]]
    z = pos @ K.T
    c,s = np.cos(z),np.sin(z)
    for spin in [False,True]:
        if spin:
            c[:,7:] *= -1
            s[:,7:] *= -1
        a,b = c.sum(1),s.sum(1)
        power = (a*a+b*b)/N
        dp = (c*b[:,None,:]-s*a[:,None,:])*(2/N)
        fs.append(power@A)
        gg.append(np.stack([dp@(K[:,i,None]*A) for i in range(3)],2).reshape(len(x),42,-1))
        ll.append((-2*(power-1)*K2)@A)
    return np.hstack(fs),np.concatenate(gg,2),np.hstack(ll)


def blocks(x):
    for j in range(0,len(x),128):
        ix = slice(j,j+128)
        yield ix,features(x[ix])


def train():
    vals,ens = [],[]
    gram = np.zeros((len(NAMES),len(NAMES)))
    for seed in TRAIN:
        z = np.load(f'51/{seed}.npz')
        e = z['e'].ravel()
        ens.append(e-e.mean())
        for _,(f,g,_) in blocks(z['x'].reshape(-1,42)):
            vals.append(f)
            v = g.reshape(-1,len(NAMES))
            gram += v.T@v
        print(seed,flush=True)
    e = np.concatenate(ens)
    f = np.vstack(vals)
    mu = f.mean(0)
    df = f-mu
    b = (2/len(e))*(df.T@e)
    h = (gram+4*df.T@(e[:,None]*df))/len(e)
    result = dict(train=TRAIN,exploratory=TEST,features=NAMES,models={})
    for name,m in [('refit',2),('charge',2+len(P)),('both',len(NAMES))]:
        a = np.zeros(len(NAMES))
        d = gram.diagonal()[:m]/len(e)
        smallest = np.linalg.eigvalsh(h[:m,:m]/np.sqrt(np.outer(d,d))).min()
        ridge = max(.1,.1-smallest)
        a[:m] = -np.linalg.solve(h[:m,:m]+ridge*np.diag(d),b[:m])
        a *= min(1.,.15/np.std(df@a))
        pred = SCALE*(b@a+.5*a@h@a)
        result['models'][name] = dict(coef=a.tolist(),center=mu@a,sd=np.std(df@a),
                                      ridge=ridge,quadratic_change=pred)
        print(name,pred,np.std(df@a),flush=True)
    spec = json.loads(Path('closure3-frozen.json').read_text())
    orig = np.zeros(len(NAMES))
    orig[:2] = spec['coefficients'][:2]
    centers = json.loads((OUT/'subsets.json').read_text())['centers']
    result['models']['frozen'] = dict(coef=orig.tolist(),center=orig[:2]@centers[:2])
    MODEL.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


def evaluate(seed):
    assert seed not in TRAIN
    z = np.load(f'51/{seed}.npz')
    model = json.loads(MODEL.read_text())
    x,g0,e = z['x'].reshape(-1,42),z['g'].reshape(-1,42),z['e']*SCALE
    rows = {k:[] for k in model['models']}
    for ix,(f,g,l) in blocks(x):
        for k,spec in model['models'].items():
            a = np.array(spec['coef'])
            u = np.tanh(f@a-spec['center'])
            d = 1-u*u
            v = g@a
            cost = .5*d*d*(v*v).sum(1)
            de = -d*((g0[ix]*v).sum(1)+.5*l@a-u*(v*v).sum(1))-cost
            rows[k].append(np.column_stack((u,SCALE*cost,SCALE*de)))
    var = {k:np.vstack(v).T.reshape(3,*e.shape) for k,v in rows.items()}
    pairs = dict(charge=('charge','parent'),both=('both','parent'),refit=('refit','frozen'),
                 radial=('charge','refit'),spin=('both','charge'),vs_frozen=('both','frozen'),
                 check=('frozen','parent'))
    r = compare(e,var,pairs)
    r.update(seed=seed,draws=e.shape[1],chains=len(e))
    if seed in TEST:
        old = json.loads((OUT/f'{seed}.json').read_text())['shifts']['charge']
        for m in old:
            np.testing.assert_allclose(r['shifts']['check'][m]['delta'],old[m]['delta'],atol=1e-11,rtol=0)
    (OUT/f'transfer-{seed}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(seed,{k:round(float(v['gradient_cost']['delta']),5) for k,v in r['shifts'].items()},flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='fit':
            train()
        elif arg=='pool':
            runs = [json.loads((OUT/f'transfer-{s}.json').read_text()) for s in TEST]
            result = dict(seeds=TEST,pooled=pool(runs))
            (OUT/'transfer.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        else:
            evaluate(int(arg))
