# SPDX-License-Identifier: Apache-2.0
"""74-electron square spin and charge band on the joint periodic field.
Base SJB credit patunz and Muse. Coordinates in Cartesian bohr. Use float64.
"""
import numpy as np
from itertools import product

def make(n,r,xp=np):
    if n!=74 or r not in (10,20):raise ValueError('Expected 74 electrons at rs 10 or 20')
    up=37
    L=np.sqrt(np.pi*n);k=2*np.pi/L
    half=sorted([p for p in product(range(-7,8),repeat=2) if p>(0,0)],key=lambda p:p[0]**2+p[1]**2)
    indices=np.asarray(half);m=(indices**2).sum(1)
    if m[up//2]==m[up//2-1]:
        raise ValueError("Open shell")
    spin=np.arange(n)<up
    same=xp.asarray(spin[:,None]==spin[None,:])
    mask=xp.asarray(~np.eye(n,dtype=bool))
    modes=np.asarray([v for v in product(range(-15,16),repeat=2)
                      if v>(0,0) and 1.5<k*np.linalg.norm(v)<6])
    centers=np.arange(3,8)
    weights=xp.asarray(np.maximum(0.,1-abs(k*np.linalg.norm(modes,axis=1)[:,None]/.75-centers)))
    freq=xp.asarray(modes.T*k)
    def cap(x):return x/(1+(x/1.5)**6)**(1/6)
    def single(params,x):
        b,c=params["base"],params["coeff"]
        pos=x.reshape(n,2)/r
        dx=pos[:,None,:]-pos[None,:,:]
        d=dx-L*xp.round(dx/L)
        radius=xp.sqrt(xp.where(mask,(d*d).sum(2),1.))*r
        rc=b[40]
        cut=xp.minimum(radius-rc,0.)**3*mask
        def poly(offset,gamma):
            a=b[offset:offset+8]
            if gamma:
                a1=(3*a[0]*rc**2-gamma)/rc**3
                a=xp.concatenate([a[:1],xp.reshape(a1,(1,)),a[1:]])
            v=0.
            for z in a[::-1]:
                v=v*radius+z
            return cut*v
        eta=xp.where(same,poly(16,0),poly(24,0))
        moved=pos+(eta[:,:,None]*d).sum(1)
        J=.5*xp.where(same,poly(0,1/3),poly(8,1.)).sum()
        spectral=[]
        for j,l in enumerate(np.unique(m)[:8]):
            phase=pos@xp.asarray(k*indices[m==l].T)
            spectral.append((xp.cos(phase).sum(0)**2+xp.sin(phase).sum(0)**2-n).sum())
            J+=b[32+j]*spectral[-1]
        sign=1.
        for group in (moved[:up],moved[up:]):
            if len(group):
                ph=group@xp.asarray(k*indices[:len(group)//2].T)
                s,ld=xp.linalg.slogdet(xp.concatenate([xp.ones((len(group),1)),xp.cos(ph),xp.sin(ph)],1))
                sign=sign*s
                J=J+ld
        t=(1-xp.cos(k*dx)).sum(-1)/k**2
        s=xp.sin(k*dx)/k
        terms=[]
        for w in [.48,.68,.95,1.35]:
            g=xp.exp(-t/w**2)*mask
            terms.extend([.5*(g*select).sum() for select in (same,~same)])
            angulars=[s]
            if len(c) in (33,41):
                a=s[:,:,:,None]*s[:,:,None,:]-(s**2).sum(-1)[:,:,None,None]*xp.eye(2)/2
                angulars.append(a.reshape(n,n,4))
            for v in angulars:
                p,q=[v*(g*select)[:,:,None] for select in (same,~same)]
                terms.extend([(p.sum(1)**2).sum()-(p**2).sum(),(q.sum(1)**2).sum()-(q**2).sum(),
                              2*(p.sum(1)*q.sum(1)).sum()])
        if len(c)==41:terms.extend(spectral)

        arg=c[:-1]@xp.stack(terms)+c[-1]
        def both(t):
            p=t[:up].sum(0)
            q=t[up:].sum(0)
            return xp.stack([(p+q)**2,(p-q)**2])
        phases=pos@freq
        a=params['band']
        z=(both(xp.cos(phases))+both(xp.sin(phases))-n)@weights
        return sign,J+cap(arg)+cap(z.reshape(-1)@a[:-1]+a[-1])
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    p=instance['params']
    n,r=int(p['N_up'])+int(p['N_dn']),float(p['rs'])
    if (instance['model'],instance['lattice'],p.get('twist','Gamma'))!=('HEG2D','square','Gamma'):
        raise ValueError('Expected square 2D Gamma')
    if int(p['N_up'])!=(n if n%2 else n//2):
        raise ValueError('Unexpected spin sector')
    return jax.vmap(make(n,r,jnp),in_axes=(None,0))
