"""Own measurements only. Run with PYTHONPATH pointing to rounds/train and rounds."""
import hashlib
from pathlib import Path
import sys
import time
import numpy as np
from train import Engine, load
from contact_trial import measure

def main(raw, weights, out, start):
    assert start in ('ordered','uniform')
    assert hashlib.sha256(Path(weights).read_bytes()).hexdigest() == '26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8'
    s, inst, _ = load(raw)
    p = dict(np.load(weights, allow_pickle=False))
    E = Engine(inst,p,'double')
    assert E.n == E.nup == 113 and E.rs == 75
    G = 2*np.pi*np.linalg.inv(p['lattice']).T
    n, seed = 128, 7511301 + int(start=='uniform')
    rng = np.random.default_rng(seed)
    t = time.monotonic()
    def step(tau, moves, drift):
        nonlocal x
        x, _, a = E.sample(p,x,tau,moves,rng.integers(2**62),drift=drift)
        return a
    def order():
        return abs(np.exp(1j*x.reshape(n,E.n,2)/E.rs @ G.T).mean(1)).min(1)
    warm = []
    def trace(kind,j,width,a):
        e,l,u,v = measure(E,p,x)
        warm.append([kind,j,width,a,e.mean(),l.min(),(u-v).mean(),order().mean()])
        print(start,'warm',warm[-1],time.monotonic()-t,flush=True)
    if start=='uniform':
        x = (rng.random((n,E.n,2))*E.cell.box*E.rs).reshape(n,-1)
        width = 0.3*np.sqrt(np.pi)*E.rs
        for j in range(50,2301,50):
            a = step(width**2,50,0)
            width *= np.exp(a-0.5)
            if j in (50,500,1000,1500,2000,2300):
                trace(0,j,width,a)
    else:
        x = ((s['site']+rng.normal(size=(n,E.n,2))*0.8/E.rs**0.25)*E.rs).reshape(n,-1)
    tau = float(s['tau'])
    for j in range(10,601,10):
        a = step(tau,10,1)
        tau *= np.exp(a-0.6)
        if j in (10,100,300,600):
            trace(1,j,tau,a)
    rows, checks = [], []
    for b in range(512):
        a = step(tau,4,1)
        c = step(tau/8,4,0)
        e,l,tl,tg = measure(E,p,x)
        rows.append([e,l,tl,tg,order(),np.full(n,a),np.full(n,c)])
        if b%64 == 0:
            checks.append(x[(b//64)*13].copy())
        if b in (0,3) or (b+1)%16==0:
            d = np.array(rows)
            mu = d[:,0].mean(0)
            elapsed = time.monotonic()-t
            print(start,b+1,mu.mean(),mu.std(ddof=1)/np.sqrt(n),(d[:,2]-d[:,3]).mean(),elapsed,flush=True)
            np.savez(out+'.tmp.npz',seed=seed,start=start,tau=tau,warm=warm,checks=checks,rows=d,seconds=elapsed,x=x)
            Path(out+'.tmp.npz').replace(out+'.npz')

if __name__=='__main__':
    main(*sys.argv[1:])
