"""Charge moments, for rs-scaled points in a periodic square or cube.
For a small cell with L < 6.6 use images=True and L > 3.3, grouping by particle.
"""
from itertools import product
def moments(xp,points,L,images=False):
    d=points.shape[-1]
    dx=points[:,None,:]-points[None,:,:]
    dx=dx-L*xp.round(dx/L)
    w=0.;v=0.
    for shift in (product(range(-1,2),repeat=d) if images else [[0]*d]):
        R=dx+L*xp.asarray(shift)
        r2=(R*R).sum(-1)
        r=xp.sqrt(xp.where(r2>0,r2,1.))
        t=xp.clip(3.3-r,0.,1.)
        u=r2*xp.sqrt(3.)/(2*xp.pi)
        a=xp.exp(3-3*u)*u**3*t**3*(10-15*t+6*t*t)
        w=w+a;v=v+R*(a/r)[:,:,None]
    M=w.sum(1);A=v.sum(1)
    W=(w*w).sum(1);V=(v*v).sum(2)
    D0=M**3-3*M*W+2*(w**3).sum(1)
    D1=M*((A*A).sum(1)-V.sum(1))-2*(A*(v*w[:,:,None]).sum(1)).sum(1)+2*(w*V).sum(1)
    return xp.stack([D0.sum(),D1.sum()])
def correction(xp,points,L,mean,coeff,images=False):
    v=xp.asarray(coeff)@(moments(xp,points,L,images)-xp.asarray(mean))
    return .5*xp.log1p(2*v+2*v*v)
