"""Two tensor widths, x in rs units, spin-up labels first.

Coefficients 0 through 3 alternate charge and spin at .95 then 1.35.
Coefficients 4 and 5 sign the inner tensor only, at the same widths.
"""
def quad(xp,x,L,up,params):
    n,d=x.shape;k=2*xp.pi/L
    delta=x[:,None,:]-x[None,:,:]
    a=1-xp.cos(k*delta)
    t=(a+a*a/6+2*a**3/45).sum(-1)/k**2
    s=xp.sin(k*delta)*(1+a/3+2*a*a/15)/k
    sig=xp.where(xp.arange(n)<up,1.,-1.)
    result=xp.zeros_like(x)
    for idx,width in enumerate([.95,1.35]):
        q=s*xp.exp(-.5*t/width**2)[:,:,None]
        T=q[:,:,:,None]*q[:,:,None,:]-(q*q).sum(-1)[:,:,None,None]*xp.eye(d)/d
        for h in range(3):
            eta=sig[:,None]*sig[None,:] if h else xp.ones((n,n))
            f=T*eta[:,:,None,None]
            Q=f.sum(1)
            v=xp.einsum('ijab,ijb->ia',Q[:,None]+Q[None,:]-2*f,q if h==2 else q*eta[:,:,None])
            result=result+params[4+idx if h==2 else 2*idx+h]*v
    return result
