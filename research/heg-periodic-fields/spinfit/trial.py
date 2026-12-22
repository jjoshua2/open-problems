"""Portable outer factor and complete squares. Run with PYTHONPATH=spinfit:spectra:joint:response."""
from pathlib import Path
from itertools import product
import numpy as np
import json
import evaluator
from pade import fields

def weights(tag):
    return json.loads(Path(__file__).with_name('weights.json').read_text())[tag]
def waves(rec):
    n,d=rec['n'],rec['dimension']
    k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    lookup={z:j for j,b in enumerate(rec['bands']) for z in b}
    rows=[(t,lookup[sum(i*i for i in t)]) for t in product(range(-20,21),repeat=d)
          if t>(0,)*d and sum(i*i for i in t) in lookup]
    G=k*np.array([t for t,j in rows]);c=np.array([rec['charge'],rec['spin']])[:,[j for t,j in rows]]
    return G,c
def factor(rec,xp=np):
    n,d=rec['n'],rec['dimension'];k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    G,w=map(xp.asarray,waves(rec));p=xp.asarray(rec['coeff'][:30]+[n*rec['offsetPerParticle']])
    z=xp.asarray(rec['coeff'][30:])
    def raw(x):
        if x.shape!=(n,d):raise ValueError('Expected scaled Cartesian coordinates')
        h=fields(xp,x[:,None]-x[None,:],k,*rec['shape'])
        Z=(h.sum(2)**2).sum((1,2))-(h*h).sum((1,2,3))
        q=x@G.T;c=xp.cos(q);s=xp.sin(q)
        def density(x):
            u=x[:n//2].sum(0);v=x[n//2:].sum(0)
            return xp.stack([u+v,u-v])
        f=(density(c)**2+density(s)**2)/n-1.
        return xp.arcsinh(evaluator.log_patch(xp,x,p,raw_output=True)+z@Z+(w*f).sum())
    return raw
def make_square(n=74,xp=np):
    """P30. Positions in bohr. 114 has a kinetic warning. See README."""
    if n not in (74,114):raise ValueError('Only 74 and 114')
    base=evaluator.make_square('g'+str(n)+'_30',xp);f=factor(weights('P30S'+str(n)),xp)
    def logpsi(X):
        sign,logabs=base(X)
        return sign,logabs+f(X.reshape(n,2)/30.)
    return logpsi
