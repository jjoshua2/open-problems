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
