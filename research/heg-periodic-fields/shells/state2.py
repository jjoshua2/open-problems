"""Independent NumPy evaluation of the new square-cell candidates, Cartesian bohr.
Base SJB credit patunz and Muse. Reference angular corrections by Grok. Apache-2.0.
"""
from pathlib import Path
from itertools import product,combinations
import numpy as np
import json

def angular(xp,params,delta,same,L):
    n=len(delta)
    rad2=(delta**2).sum(-1)
    cutoff=xp.maximum(1-4*rad2/L**2,0)**3
    xy=delta[:,:,0]+1j*delta[:,:,1]
    moments={};fields={}
    ans=0.
    harmonics=[1,2,3,4,6]
    def dot(a,b):
        return xp.real(a*xp.conj(b)).sum()
    for j,w in enumerate([1.2,2.,3.]):
        g=cutoff*xp.exp(-rad2/(2*w*w))
        for l in range(1,7):
            z=g*xy**l
            a,b=z*same,z*(~same)
            p,q=a.sum(1),b.sum(1)
            u,v,t=params['angular'][j,l]
            ans+=.5*u*(dot(p,p)-dot(a,a))+v*dot(p,q)+.5*t*(dot(q,q)-dot(b,b))
            fields[j,l]=z/(3*np.exp(-2/w**2)*2**l)
            moments[j,l]=fields[j,l].sum(1)
    if 'ext' in params:
        norm={k:v/xp.sqrt(1+xp.real(v*xp.conj(v))) for k,v in moments.items()}
        terms=[]
        for i,j in combinations(range(3),2):
            for l in harmonics:
                terms.append(dot(moments[i,l],moments[j,l])-dot(fields[i,l],fields[j,l]))
        for j in range(3):
            for a,b in [(1,1),(1,2),(2,2),(2,4),(3,3)]:
                terms.append(dot(norm[j,a]*norm[j,b],norm[j,a+b]))
        for j in range(3):
            for l in harmonics:
                f=norm[j,l]**2
                terms.append(dot(f,f))
        ans-=params['ext']@xp.stack(terms)/n
    return ans

def make(n,r,xp=np):
    up=n if n%2 else n//2
    L=np.sqrt(np.pi*n);k=2*np.pi/L
    half=sorted([p for p in product(range(-7,8),repeat=2) if p>(0,0)],key=lambda p:p[0]**2+p[1]**2)
    indices=np.asarray(half);m=(indices**2).sum(1)
    if m[up//2]==m[up//2-1]:
        raise ValueError("Open shell")
    spin=np.arange(n)<up
    same=xp.asarray(spin[:,None]==spin[None,:])
    mask=xp.asarray(~np.eye(n,dtype=bool))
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
        if len(c)==22:
            terms.append(angular(xp,params,d,same,L))
        arg=c[:-1]@xp.stack(terms)+c[-1]
        J+=local_log(xp,pos,up,L,params['local'],params['local_mu'])
        J+=star_log(xp,pos,L,params['star_mu'],params['star_w'])
        return sign,J+arg/(1+(arg/1.5)**6)**(1/6)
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
    if (n,r)!=(74,30):raise ValueError('74/30 weights only')
    return jax.vmap(make(n,r,jnp),in_axes=(None,0))

"""Add to log |psi|. Caller supplies rs-scaled positions (N,2), up spins first.
Use jax.numpy or numpy as xp. The fit is specific to the capped 74/30 research model.
"""
def local_log(xp,x,up,L,coeff,mu):
    n=x.shape[0]
    d=x[:,None,:]-x[None,:,:]
    d=d-L*xp.round(d/L)
    r2=xp.sum(d*d,-1)
    r=xp.sqrt(xp.where(r2>0,r2,1.))
    t=xp.clip(3.3-r,0.,1.)
    a=r2*xp.sqrt(3.)/(2*xp.pi)
    # Evaluate w e^(2i theta) and w e^(6i theta) as smooth polynomials.
    pref=xp.exp(3-3*a)*t**3*(10-15*t+6*t*t)
    z=(d[:,:,0]+1j*d[:,:,1])**2*xp.sqrt(3.)/(2*xp.pi)
    q=pref*a*a*z
    s=xp.where(xp.arange(n)<up,1.,-1.)
    def norm(y):
        v=y.sum(1)
        return xp.real(v*xp.conj(v)).mean()
    F=xp.stack([norm(q),norm(q*s[:,None]*s[None,:]),norm(pref*z**3)])
    y=xp.asarray(coeff)@(F-xp.asarray(mu))
    return .5*xp.log1p(2*y+2*y*y)


"""Amplitude for an unpolarized square/cube in rs units. Sum images by label first."""
from itertools import product
def stars(xp,pos,L,radius,rc,width):
    n,d=pos.shape
    R=pos[:,None,:]-pos[None,:,:];R=R-L*xp.round(R/L)
    w=b=T=0.
    for period in (product(range(-1,2),repeat=d) if L<2*rc else [(0,)*d]):
        y=R+L*xp.asarray(period)
        r2=(y*y).sum(-1);r=xp.sqrt(xp.where(r2>0,r2,1.))
        t=xp.clip((rc-r)/width,0.,1.);u=r2/(radius*radius)
        a=u**3*xp.exp(3-3*u)*t**3*(10-15*t+6*t*t)
        e=y/r[:,:,None];w=w+a;b=b+a[:,:,None]*e
        T=T+(a*(d/(d-1))**.5)[:,:,None,None]*(e[:,:,:,None]*e[:,:,None,:]-xp.eye(d)/d)
    T=T.reshape(n,n,d*d)
    sig=xp.where(xp.arange(n)<n//2,1.,-1.)
    s=sig[:,None]*sig[None,:]
    def star(X,v,high=False):
        A=X.sum(1);B=(X*v[:,:,None]).sum(1)
        W=(X*X).sum(2);M=v.sum(1)
        aa=(A*A).sum(1)-W.sum(1)
        ab=(A*B).sum(1)-(v*W).sum(1)
        if not high:return (M*aa-2*ab).sum()
        C=(X*(v*v)[:,:,None]).sum(1)
        ac=(A*C).sum(1)-(v*v*W).sum(1)
        bb=(B*B).sum(1)-(v*v*W).sum(1)
        return ((M*M-(v*v).sum(1))*aa-4*M*ab+4*ac+2*bb).sum()
    a=w[:,:,None];r=s[:,:,None]
    return xp.stack([star(a,w),star(b,w),star(T,w),star(a*r,w*s),star(b*r,w*s),
                     star(T*r,w*s),star(b,w*s),star(a,w,True),star(b,w,True),
                     star(b*r,w),star(T*r,w)])
def star_log(xp,pos,L,mu,w):
    d=pos.shape[1];a=(2*xp.pi/3**.5)**.5
    r,rc=(a,2.75) if d==2 else (3**.5/2*(8*xp.pi/3)**(1/3),2.4)
    f=xp.concatenate([stars(xp,pos,L,a,3.3,1.),stars(xp,pos,L,r,rc,rc-r)])
    v=(f-mu)@w
    return xp.arcsinh(v)+(v/xp.sqrt(1+v*v))**3/6
