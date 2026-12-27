"""Exploratory scale tests. Only the original 301/302 chains fit the one scalar."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from paired import compare, pool
from density import GROUPS, ROOT, OUT, save, setup
import basis2
import transfer3


def rows(pr,seed):
    """Return energy, U, gradient cost and local shift in microhartree per electron."""
    z = np.load(f'{pr}/{seed}.npz')
    scale = 1e6/(21 if pr in (38,39) else 14)
    e = scale*z['e']
    if pr in (39,51):
        return e,dict(full=(z['u'],scale*z['cost'],scale*z['shift']))
    inst,old,r = setup(pr)
    module = basis2 if pr==38 else transfer3
    x,g0 = z['x'].reshape(-1,42), z['g'].reshape(-1,42)
    specs = dict(old=old)
    if seed not in GROUPS[pr]:
        specs['full'] = json.loads((ROOT/f'adapt-{pr}.json').read_text())['models']['full']
    out = {k:np.empty((len(x),3)) for k in specs}
    for ix,f in module.blocks(x*r):
        for k,spec in specs.items():
            u,g,l = basis2.changes(*f,spec)
            g *= r
            cost = .5*(g*g).sum(1)
            de = -.5*l*r*r-(g0[ix]*g).sum(1)-cost
            out[k][ix] = np.stack((u,scale*cost,scale*de),axis=1)
    return e,{k:v.T.reshape(3,*e.shape) for k,v in out.items()}


def energy(e,u,c,t):
    return np.average(e+t*t*c,weights=np.exp(2*t*u))


def train(pr):
    runs = []
    for seed in GROUPS[pr]:
        e,data = rows(pr,seed)
        u,c,_ = data['old']
        runs.append((e-e.mean(),u,c))
    def loss(t):
        return np.mean([energy(*a,t) for a in runs])
    fit = minimize_scalar(loss,method='bounded',bounds=(0.,1.5))
    assert fit.success
    alpha = min([0.,1.,1.5,float(fit.x)],key=loss)
    print(pr,'training only',alpha,loss(alpha),flush=True)
    save(f'scale-fit-{pr}',dict(train=GROUPS[pr],alpha=alpha,training_delta=loss(alpha)))


def differential(e,u,c,t):
    # One ratio for each reference distribution. Estimate the derivative
    # and curvature from whole-chain sums and a delete-one-chain jackknife.
    y = e-e.mean()+t*t*c
    w = np.exp(2*t*u)
    pieces = np.stack([(w*v).sum(1) for v in (1.,u,u*u,y,y*u,y*u*u,c,c*u)],axis=1)
    total = pieces.sum(0)
    def values(stats):
        a,b,d,m,p,q,k,g = (stats/stats[...,0:1]).T
        slope = 2*t*k + 2*(p-b*m)
        curve = 2*k + 8*t*(g-b*k) + 4*(q-m*d-2*b*(p-b*m))
        return np.column_stack((slope,curve))
    s = values(total)[0]
    loo = values(total-pieces)
    err = loo.std(0)*np.sqrt(len(loo)-1)
    h = .001
    before,base,after = [energy(e-e.mean(),u,c,t+ds) for ds in (-h,0.,h)]
    np.testing.assert_allclose(s,[(after-before)/(2*h),(after+before-2*base)/h**2],atol=2e-6,rtol=2e-6)
    return [dict(delta=a,se=b) for a,b in zip(s,err)]


def test(pr,seed):
    e,data = rows(pr,seed)
    t0 = float(pr in (39,51))
    def shift(params,s):
        u,c,de = params
        t = s-t0
        return t*u,t*t*c,t*(de+(1-2*t0)*c)-t*t*c
    var = {k:shift(data['full'],s) for k,s in [('zero',0.),('low',.85),('full',1.),('high',1.15)]}
    pairs = dict(versus_original=('full','zero'),low=('low','full'),high=('high','full'))
    if 'old' in data:
        a = json.loads((OUT/f'scale-fit-{pr}.json').read_text())
        assert seed not in a['train']
        if a['alpha']>0.:
            var['scaled'] = shift(data['old'],a['alpha'])
            pairs['scaled'] = ('scaled','zero')
            pairs['refit_vs_scaled'] = ('full','scaled')
    anchor = 'full' if t0 else 'zero'
    del var[anchor]
    pairs = {k:tuple('parent' if x==anchor else x for x in row) for k,row in pairs.items()}
    out = compare(e,var,pairs,max_shift=1.5)
    slope,curve = differential(e,*data['full'][:2],1.-t0)
    out['shifts'].update(slope={'gradient_cost':slope},curve={'gradient_cost':curve})
    out.update(seed=seed,chains=len(e),draws=e.shape[1])
    path = f'adapt-{seed}' if t0==0. else str(seed)
    base = json.loads((OUT/(path+'.json')).read_text())['shifts']
    base = base['full' if t0==0. else 'candidate_minus_original']
    for method in ('gradient_cost','local'):
        for k in ('delta','se'):
            np.testing.assert_allclose(base[method][k],out['shifts']['versus_original'][method][k],atol=1e-10)
    save(f'scale-{seed}',out)
    return out


if __name__=='__main__':
    for arg in sys.argv[1:]:
        pr = int(arg)
        if pr in GROUPS:
            train(pr)
        seeds = {38:[380311,380312],39:[390270,390271],50:[500311,500312],51:[510280,510281]}[pr]
        summary = pool([test(pr,s) for s in seeds])
        print(pr,summary['slope'],summary['curve'],flush=True)
        save(f'scale-{pr}',dict(seeds=seeds,pooled=summary))
