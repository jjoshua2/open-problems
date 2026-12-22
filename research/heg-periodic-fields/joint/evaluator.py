"""Portable log multiplier and complete square-cell evaluators. Coordinates for log_patch
are in units of rs. make_square consumes positions in BOHR. Use balanced spin blocks.
NumPy reference, also written for array backends with x64 support.
"""
from pathlib import Path
from itertools import product
import json
import numpy as np

def _read():
    return json.loads(Path(__file__).with_name('weights.json').read_text())

def log_patch(xp,x,p,triangular=False,raw_output=False):
    """Add this to the log absolute value on the original electron coordinates.
    Balanced square/cube or triangular supercell with equal sides at 60 degrees.
    p contains 23 parent patch coefficients or 31 residual coefficients.
    """
    n,d=x.shape
    if n%2 or d not in [2,3] or (triangular and d!=2):raise ValueError("Unsupported geometry")
    L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    if triangular:L=(n*2*np.pi/np.sqrt(3))**.5
    if L*(np.sqrt(.75) if triangular else 1)<6:raise ValueError("Cell too small for this cutoff")
    v=x[:,None,:]-x[None,:,:]
    if triangular:
        H=xp.asarray([[L,0],[.5*L,L*np.sqrt(.75)]])
        v=v-xp.round(v@xp.linalg.inv(H))@H
    else:v=v-L*xp.round(v/L)
    v=v/3
    t=(v*v).sum(-1);y=t-.42
    w=xp.maximum(1.-t,0.)**3*(1-xp.eye(n))
    s=xp.where(xp.arange(n)<n//2,1.,-1.)
    sig=s[:,None]*s[None,:]
    poly=p[4]+p[9]*sig
    for j in range(3,-1,-1):poly=poly*y+p[j]+p[j+5]*sig
    raw=.5*(poly*w).sum()
    W=xp.stack([w,y*w,w*sig,y*w*sig])
    fields=xp.einsum('aij,ijd->aid',W,v)
    # Gram of fields minus all repeated-neighbor contributions.
    gram=xp.einsum('aid,bid->ab',fields,fields)-xp.einsum('aij,bij,ij->ab',W,W,t)
    raw=raw+(gram[np.tril_indices(4)]*p[10:20]).sum()
    def gate(v,s,order):
        z=v/s;u=z/xp.sqrt(1+z*z)
        return s*(xp.arcsinh(z)+(order>=1)*u**3/6+(order>=2)*.175*u**5)
    if len(p)==23:
        return gate(raw+p[20],p[21],p[22])
    if len(p)!=31:raise ValueError("Supply one patch at a time")
    tensor=xp.einsum('aij,ijk,ijl->aikl',W,v,v)
    tensor=tensor-xp.einsum('aij,ij->ai',W,t)[:,:,None,None]*xp.eye(d)/d
    quad=xp.einsum('aikl,bikl->ab',tensor,tensor)-(1-1/d)*xp.einsum('aij,bij,ij->ab',W,W,t*t)
    value=raw+p[30]+(quad[np.tril_indices(4)]*p[20:30]).sum()
    return value if raw_output else gate(value,2.,2)

def gaussian(xp,x):
    n,d=x.shape
    L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    k=2*np.pi/L
    angle=k*(x[:,None]-x[None,:])
    v=1-xp.cos(angle)
    t=(v+v**2/6+2*v**3/45).sum(-1)/(k*k)
    f=xp.sin(angle)*(1+v/3+2*v*v/15)/k
    h=xp.exp(-2*t)[:,:,None]*f
    return (h.sum(1)**2).sum()-(h*h).sum()

def log_residual(xp,x,record):
    """Balanced spin blocks. Coordinates scaled by rs, cubic or square cells only."""
    n,d=x.shape
    c=record["coeff"]
    p=xp.asarray(c[:30]+[n*record["offsetPerParticle"]])
    return xp.arcsinh(log_patch(xp,x,p,raw_output=True)+c[30]*gaussian(xp,x))

def make_square(key='g114_30',xp=np,backflow=None):
    """Portable square SJB plus the additive amplitude. The spin-up block comes first.
    Uses patunz/Muse SJB conventions from ../return/evaluator.py (Apache-2.0).
    Returns a callable that maps Cartesian positions in bohr to (sign, logabs).
    """
    if key not in ('alt74_30','alt114_30','g74_30','g114_30'):
        raise ValueError('Choose g74_30 or g114_30 for the correction, alt74_30 or alt114_30 for the parent.')
    model=_read();rec=model['residuals']['S74']
    z=model['square'][key.replace('g','alt')];n=z['n'];r=z['rs'];m=n//2
    b=xp.asarray(z['base']);p=xp.asarray(z['patch']);qcase=xp.asarray(z['residual'])
    L=np.sqrt(np.pi*n)
    modes=sorted([v for v in product(range(-8,9),repeat=2) if v>(0,0)],key=lambda v:v[0]**2+v[1]**2)
    a=np.array(modes);sq=(a*a).sum(1)
    assert m%2==1 and sq[m//2-1]<sq[m//2]
    k=xp.asarray(a*2*np.pi/L);shells=np.unique(sq)[:8]
    same=xp.asarray((np.arange(n)<m)[:,None]==(np.arange(n)<m)[None,:])
    mask=xp.asarray(~np.eye(n,dtype=bool))
    def single(X):
        x=X.reshape(n,2)/r;v=x[:,None]-x[None,:];v=v-L*xp.round(v/L)
        dist=r*xp.sqrt(xp.where(mask,(v*v).sum(2),1.))
        rc=b[40];cut=xp.minimum(0.,dist-rc)**3*mask
        def pair(i,gamma):
            c=b[i:i+8];w=c[-1]
            for j in range(6,0,-1):w=w*dist+c[j]
            if gamma:w=w*dist+(3*c[0]*rc**2-gamma)/rc**3
            return (w*dist+c[0])*cut
        J=.5*xp.where(same,pair(0,1/3),pair(8,1.)).sum()
        y=x+(v*xp.where(same,pair(16,0),pair(24,0))[:,:,None]).sum(1)
        if backflow is not None:y=y+backflow(x)
        for j,l in enumerate(shells):
            phase=x@k[sq==l].T
            J+=b[32+j]*(xp.cos(phase).sum(0)**2+xp.sin(phase).sum(0)**2-n).sum()
        sign=1.
        for Y in (y[:m],y[m:]):
            q=Y@k[:m//2].T
            s,vv=xp.linalg.slogdet(xp.concatenate([xp.ones((m,1)),xp.cos(q),xp.sin(q)],axis=1))
            J+=vv;sign*=s
        if key.startswith('g'):J+=log_residual(xp,x,rec)
        return sign,J+log_patch(xp,x,p)+log_patch(xp,x,qcase)
    return single
