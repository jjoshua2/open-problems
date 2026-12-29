"""Independent derivatives of psi on every coordinate of 8 retained points per run.
Only the log-amplitude/phase path is used in this fourth order stencil.
Output also feeds op_verify.py logpsi-check. Inputs are never filtered.
"""
import json
import sys
from pathlib import Path

import numpy as np
from train import Engine, load


def check(E,p,x,h):
    d = x.size
    step = h*np.eye(d)
    points = np.vstack((x,x+step,x-step,x+2*step,x-2*step))
    log,sg,*_ = E.run(p,points)
    if not np.isfinite(log).all() or not (abs(sg)==1).all():
        raise ValueError('invalid stencil')
    r = np.expm1(log[1:]-log[0])
    flip = sg[1:]!=sg[0]
    r[flip] = -2-r[flip]
    a,b,c,d = r.reshape(4,-1)
    # psi(x+shift)/psi(x)-1 cancels the central coefficient analytically.
    grad = (8*(a-b)-(c-d))/(12*h)
    lap = (16*(a+b)-(c+d))/(12*h*h)
    return -0.5*np.sum(lap), 0.5*(grad@grad), int(flip.sum())


def main(raw, weights, out, *runs):
    _,inst,_ = load(raw)
    p = dict(np.load(weights,allow_pickle=False))
    E = Engine(inst,p,'double')
    xs, expected = [], []
    for i,run in enumerate(runs):
        d = np.load(run,allow_pickle=False)
        assert d['seed']==7511301+i and d['rows'].shape==(512,7,128)
        xs.extend(d['checks'])
        expected.extend(d['rows'][64*j,:4,j*13] for j in range(8))
    assert len(xs)==16
    xs=np.stack(xs)
    a = 1e6/E.n
    e,l,s,lap,g = E.energy(p,xs)
    tl,tg = -(lap+g)/(2*E.rs**2),g/(2*E.rs**2)
    np.testing.assert_allclose(np.stack([e*a,l,tl*a,tg*a],axis=1),expected,atol=1e-7,rtol=0)
    np.savez(out+'.npz',x=xs,logpsi=l+1j*np.pi*(s<0))
    evidence = []
    for h in (0.2,0.1):
        y = np.asarray([check(E,p,x,h) for x in xs])
        record = dict(step_bohr=h,phase_flips=int(y[:,2].sum()),
                      kinetic_delta=((y[:,0]-tl)*a).tolist(),gradient_delta=((y[:,1]-tg)*a).tolist())
        print(h, max(abs(np.array(record['kinetic_delta']))),max(abs(np.array(record['gradient_delta']))),flush=True)
        evidence.append(record)
    Path(out+'.json').write_text(json.dumps(evidence,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main(*sys.argv[1:])
