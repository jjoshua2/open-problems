"""Portable correction. Put joint/ on PYTHONPATH. Positions scaled by rs except make_square (bohr)."""
from pathlib import Path
import json
import numpy as np
import evaluator

def weights(tag='P25'):
    return json.loads(Path(__file__).with_name('weights.json').read_text())[tag]

def fields(xp,delta,k,b,cut,eps):
    a=k*delta;v=1-xp.cos(a)
    t=(v+v*v/6+2*v**3/45).sum(-1)/(k*k)
    s=xp.sin(a)*(1+v/3+2*v*v/15)/k
    r=xp.sqrt(2*t+eps*eps);f=((1+b)/(1+b*r))**2/r
    if cut>0:f=f*xp.exp(-2*t/(cut*cut))
    return xp.stack([s*xp.exp(-2*t)[...,None],s*f[...,None]],0)

def log_pade(xp,x,record):
    n,d=x.shape
    if d!=record['dimension']:raise ValueError('Incompatible dimension')
    k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    h=fields(xp,x[:,None,:]-x[None,:,:],k,*record['shape'])
    z=(h.sum(2)**2).sum((1,2))-(h*h).sum((1,2,3))
    c=record['coeff']
    p=xp.asarray(c[:30]+[n*record['offsetPerParticle']])
    return xp.arcsinh(evaluator.log_patch(xp,x,p,raw_output=True)+z@xp.asarray(c[30:]))

def make_square(n=74,xp=np):
    """Frozen p74 or p114, rs=30, Cartesian bohr coordinates, balanced blocks."""
    if n not in (74,114):raise ValueError('Use 74 or 114')
    f=evaluator.make_square('g'+str(n)+'_30',xp);rec=weights()
    def single(X):
        sign,log=f(X)
        return sign,log+log_pade(xp,X.reshape(n,2)/30,rec)
    return single

def make_extended(n=114,xp=np,variant='all'):
    """Experimental pair + Padé model on the g parent. Input in bohr. Replaces the P25 factor."""
    if n not in (74,114):raise ValueError('Use 74 or 114')
    m=json.loads((Path(__file__).parent/'data'/('modelsS'+str(n)+'.json')).read_text())
    t=m['models'][variant];c=t['t']
    k=2*np.pi/np.sqrt(n*np.pi)
    lookup={z:j for j,b in enumerate(m['bands']) for z in b}
    waves=[(i,j) for i in range(21) for j in range(-20,21) if (i,j)>(0,0) and i*i+j*j in lookup]
    G=xp.asarray(np.array(waves)*k)
    w=xp.asarray([c[32+lookup[i*i+j*j]] for i,j in waves])
    p=xp.asarray(c[:30]+[t['offset']])
    base=evaluator.make_square('g'+str(n)+'_30',xp)
    def single(X):
        sign,log=base(X);x=X.reshape(n,2)/30
        h=fields(xp,x[:,None]-x[None,:],k,2.5,0.,.05)
        Z=(h.sum(2)**2).sum((1,2))-(h*h).sum((1,2,3))
        phase=x@G.T
        charge=(xp.cos(phase).sum(0)**2+xp.sin(phase).sum(0)**2)/n-1
        u=evaluator.log_patch(xp,x,p,raw_output=True)+xp.asarray(c[30:32])@Z+charge@w
        return sign,log+xp.arcsinh(u)
    return single
