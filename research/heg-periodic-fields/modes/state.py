# SPDX-License-Identifier: Apache-2.0
"""Balanced Gamma electron gas in Cartesian bohr. Use 64-bit arithmetic.
The polynomial SJB parameters are from patunz. See README for lineage.
"""
from itertools import product
import numpy as np

def make(instance,xp=np):
    p=instance['params']
    u=int(p['N_up'])
    r=float(p['rs'])
    n=2*u
    d=3 if n==14 else 2
    if (p['N_dn']!=u or p.get('twist','Gamma')!='Gamma' or
        (instance['model'],instance['lattice'],u) not in
        [('HEG3D','sc',7),('HEG2D','square',13)] or
        r not in ((30,40,60,70,80,90) if d==3 else (10,20,30))):
        raise ValueError('Expected a supported closed-shell Gamma cell')
    L=float((n*np.pi*(4/3 if d==3 else 1))**(1/d))
    k=2*np.pi/L
    rc=r*L/2
    q=np.asarray([a for a in product(range(-3,4),repeat=d)
                  if a>(0,)*d and sum(t*t for t in a)<=13])
    m=(q*q).sum(1)
    sort=np.argsort(m,kind="stable")
    q,m=q[sort],m[sort]
    shells=np.unique(m)
    freq=xp.asarray(k*q.T)
    bins=xp.asarray((m[:,None]==shells).astype(float))
    occ=1 if d==3 else 3
    take=m<=shells[occ+2]
    pairfreq=xp.asarray(k*q[take].T)
    pairs=xp.asarray((m[take,None]==shells[:occ+3]).astype(float))
    same=(np.arange(n)<u)
    same=same[:,None]==same[None,:]
    masks=xp.asarray(np.stack([same,~same]))
    same=xp.asarray(same)
    mask=xp.asarray(~np.eye(n,dtype=bool))
    widths=xp.asarray([.48,.68,.95,1.35])
    def local(delta,w):
        a=1-xp.cos(k*delta)
        t=(a+a*a/6+2*a**3/45).sum(-1)/k**2
        s=xp.sin(k*delta)*(1+a/3+2*a*a/15)/k
        f=xp.exp(-t[None]/w[:,None,None]**2)*mask
        return s,f[:,None]*masks[None]
    def move(s,g,v):
        return (s*(v.reshape(-1,2,1,1)*g).sum((0,1))[:,:,None]).sum(1)
    def contractions(f):
        a=f.sum(3)
        own=(a*a).sum((2,3))-(f*f).sum((2,3,4))
        cross=2*(a[:,0]*a[:,1]).sum((1,2))
        return xp.concatenate([own,cross[:,None]],1)
    sig=xp.asarray(np.where(np.arange(n)<u,1.,-1.))
    G=q[m<=4]
    G=np.vstack((G,-G))
    occq=np.vstack((np.zeros((1,d),dtype=int),q[m<=shells[occ-1]]))
    dots=G@occq.T
    g2=(G**2).sum(1)[:,None]
    high=g2+2*dots+(occq**2).sum(1)[None,:]>shells[occ-1]
    W=xp.asarray(np.exp(-.06*k*k*g2)/(.4+k*k*(.5*g2+dots)))
    Q=xp.asarray(high)
    perp=xp.asarray(high & (g2==1) & (dots==0))
    G=xp.asarray(k*G.T)
    def single(params,x):
        b,v,c=params['base'],params['field'],params['node']
        pos=x.reshape(n,d)/r
        delta=pos[:,None]-pos
        dx=delta-L*xp.round(delta/L)
        dist=r*xp.sqrt(xp.where(mask,(dx*dx).sum(-1),1.))
        cut=xp.where(mask & (dist<rc),(dist-rc)**3,0.)
        def poly(off,gamma=0):
            a=b[off:off+8]
            if gamma:
                w=(3*rc**2*a[0]-gamma)/rc**3
                a=xp.concatenate([a[:1],xp.reshape(w,(1,)),a[1:]])
            z=0.
            for t in a[::-1]:z=z*dist+t
            return cut*z
        base=xp.where(same,poly(0,1/(d+1)),poly(8,1/(d-1))).sum()/2
        eta=xp.where(same,poly(16),poly(24))
        y0=pos+(dx*eta[:,:,None]).sum(1)
        s,g=local(delta,widths)
        y=y0+(dx*(eta*xp.where(same,c[0],c[1]))[:,:,None]).sum(1)+move(s,g,c[2:10])
        y+=move(*local(y0[:,None]-y0,widths[1:3]),c[10:14])
        if c.shape[0]>17:
            co,si=xp.cos(k*pos),xp.sin(k*pos)
            def flow(a):
                return k*a*(si*(a*co).sum(0)-co*(a*si).sum(0))
            y+=c[17]*flow(sig[:,None])+c[18]*flow(1.)
        # One pairing determinant. Phase differences separate into two products.
        ph=y@pairfreq
        weights=2*(pairs@xp.concatenate([xp.ones(occ),c[14:17]]))
        def kernel(z):return (z[:u]*weights)@z[u:].T
        if c.shape[0]>19:
            gp=pos@G
            gc,gs=xp.cos(gp),xp.sin(gp)
            def modes(a):
                C,S=(a*gc).sum(0),(a*gs).sum(0)
                return a*(gc*C+gs*S)-1.,a*(gs*C-gc*S)
            cr,ci=modes(1.)
            sr,si=modes(sig[:,None])
            wc=W*(c[19]+c[20]*Q)+c[22]*perp
            ws=W*(c[21]*Q)
            re=1.+cr@wc+sr@ws
            im=ci@wc+si@ws
            nocc=occq.shape[0]-1
            a,sn=xp.cos(ph),xp.sin(ph)
            orbc=xp.concatenate([a[:,:nocc]*re[:,1:]-sn[:,:nocc]*im[:,1:],a[:,nocc:]],1)
            rs=xp.concatenate([sn[:,:nocc]*re[:,1:]+a[:,:nocc]*im[:,1:],sn[:,nocc:]],1)
            matrix=re[:u,:1]*re[u:,0]+kernel(orbc)+kernel(rs)
        else:matrix=1+kernel(xp.cos(ph))+kernel(xp.sin(ph))
        sign,mag=xp.linalg.slogdet(matrix)
        base+=mag-(u-1)*np.log(2.)
        def two(z):
            a=z[:u].sum(0)
            b=z[u:].sum(0)
            return xp.stack([(a+b)**2,(a-b)**2])
        ph=pos@freq
        power,spin=(two(xp.cos(ph))+two(xp.sin(ph))-n)@bins
        base+=power[:4]@b[32:36]
        T=(s[:,:,:,None]*s[:,:,None,:]-xp.eye(d)*(s*s).sum(2)[:,:,None,None]/d).reshape(n,n,d*d)
        features=xp.concatenate([g.sum((2,3))/2,contractions(g[:,:,:,:,None]*s),
                                 contractions(g[:,:,:,:,None]*T)],1)
        t=v[:32]@features.reshape(-1)+v[32:32+len(shells)]@power+v[-1]
        if d==3:t+=v[44:56]@spin
        cap=6. if d==3 else 1.5
        return sign,base+t/(1+(t/cap)**6)**(1/6)
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance,jnp),in_axes=(None,0))
