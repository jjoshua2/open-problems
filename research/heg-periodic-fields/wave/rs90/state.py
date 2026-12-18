# SPDX-License-Identifier: Apache-2.0
"""14-electron cubic Gamma rs=90 research candidate, all positions in bohr.
The 36-parameter SJB form and base coefficients come from patunz/qmbl-heg2d.
Uses ordinary differentiation, with no derivative overrides. Use float64.
"""
from itertools import product
import math
import numpy as np

def make(instance,xp=np):
    p=instance['params']
    if (instance['model'],instance['lattice'],p['N_up'],p['N_dn'],float(p['rs']),p.get('twist','Gamma')) != ('HEG3D','sc',7,7,90.,'Gamma'):
        raise ValueError('Expected HEG3D sc_14_P_7_7_90')
    n=14
    r=90.
    L=(4*math.pi*n/3)**(1/3)
    k=2*math.pi/L
    rc=L*r/2
    # One row per pair of reciprocal vectors. The old spectrum and all
    # twelve new shell powers share one trigonometric evaluation.
    h=sorted([v for v in product(range(-3,4),repeat=3)
              if v>(0,0,0) and k*k*sum(e*e for e in v)<=36],
             key=lambda v:sum(e*e for e in v))
    h=np.asarray(h)
    norms=(h*h).sum(1)
    shells=np.unique(norms)
    assert len(shells)==12
    freq=xp.asarray(k*h.T)
    bins=xp.asarray((norms[:,None]==shells).astype(float))
    j=np.arange(n)<7
    parallel=xp.asarray(j[:,None]==j[None,:])
    channels=xp.asarray(np.stack([j[:,None]==j[None,:],j[:,None]!=j[None,:]]))
    mask=xp.asarray(~np.eye(n,dtype=bool))
    t=math.pi*26*50**2/(2*5382.305237705831)*(r/50)**1.5
    q=k*np.sqrt(shells);z=q*q/4
    erfc=np.array([math.erfc(2*math.sqrt(t)*a/r) for a in q])
    spectrum=xp.asarray(-(1+r/20)*t/r*3/n/q**2*erfc*np.exp(-z)*z*(1-2*z/7))
    widths=xp.asarray([.48,.68,.95,1.35])
    def cap(t):return t/(1+(t/1.5)**6)**(1/6)
    def contractions(f):
        net=f.sum(3)
        own=(net*net).sum((2,3))-(f*f).sum((2,3,4))
        cross=2*(net[:,0]*net[:,1]).sum((1,2))
        return xp.concatenate([own,cross[:,None]],axis=1)
    def single(params,x):
        b=params['base'];c=params['sixth'];v=params['residual']
        pos=x.reshape(n,3)/r
        delta=pos[:,None]-pos
        d=delta-L*xp.round(delta/L)
        dist=r*xp.sqrt(xp.where(mask,(d*d).sum(-1),1.))
        cut=xp.where(mask & (dist<rc),(dist-rc)**3,0.)
        def poly(off,gamma=0):
            a=b[off:off+8]
            if gamma:
                a1=(3*rc**2*a[0]-gamma)/rc**3
                a=xp.concatenate([a[:1],xp.reshape(a1,(1,)),a[1:]])
            y=0.
            for w in a[::-1]:y=y*dist+w
            return cut*y
        eta=xp.where(parallel,poly(16),poly(24))
        y=pos+(d*eta[:,:,None]).sum(1)
        base=xp.where(parallel,poly(0,.25),poly(8,.5)).sum()/2
        ph=pos@freq
        power=(xp.cos(ph).sum(0)**2+xp.sin(ph).sum(0)**2-n)@bins
        base+=power[:4]@b[32:36]
        orb=(y@freq[:,:3]).reshape(2,7,3)
        sign,mag=xp.linalg.slogdet(xp.concatenate([xp.ones((2,7,1)),xp.cos(orb),xp.sin(orb)],2))
        base+=mag.sum()
        a=1-xp.cos(k*delta)
        t6=(a+a**2/6+2*a**3/45).sum(-1)/k**2
        s=xp.sin(k*delta)*(1+a/3+2*a*a/15)/k
        T=(s[:,:,:,None]*s[:,:,None,:]-xp.eye(3)*(s*s).sum(2)[:,:,None,None]/3).reshape(n,n,9)
        w=xp.exp(-t6[None]/widths[:,None,None]**2)*mask
        g=w[:,None]*channels[None]
        vector=xp.concatenate([g.sum((2,3))/2,contractions(g[:,:,:,:,None]*s)],1)
        local=xp.concatenate([vector,contractions(g[:,:,:,:,None]*T)],1)
        h=cap(c[:-1]@vector.reshape(-1)+c[-1])
        amplitude,center=params['spectrum']
        u=xp.tanh(amplitude*(spectrum@power-center))
        extra=v[:32]@local.reshape(-1)+v[32:44]@power+v[44]*h+v[45]*u+v[46]
        return sign[0]*sign[1],base+h+u+cap(extra)
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance,jnp),in_axes=(None,0))
