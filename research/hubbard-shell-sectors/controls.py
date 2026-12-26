"""Same-sign intervention. All energy columns are totals in t=1 units."""
import numpy as np
from scipy.optimize import minimize_scalar
from models import gutz,normalized

def krylov(H,p,n):
    q=[p]
    for _ in range(n):
        y=H@q[-1]
        scale=np.linalg.norm(y)
        for _ in range(2):
            for v in q:
                y-=(v@y)*v
        if np.linalg.norm(y)<max(scale,1)*1e-11: break
        q.append(normalized(y))
    return np.stack(q,axis=1)

def energy(H,Q):
    A=Q.T@(H@Q)
    return np.linalg.eigvalsh((A+A.T)*.5)[0]

def plus(H,Q,v):
    v=v-Q@(Q.T@v)
    if np.linalg.norm(v)<1.e-10: return energy(H,Q)
    v=v-Q@(Q.T@v)
    return energy(H,np.column_stack([Q,normalized(v)]))

def switch(H,T,p):
    """Optimize the isolated switched trial, then add it to the K2 subspace.
    Form p - t(1-a)(H-E)p before taking the exponential, including p=0.
    R is the sum over individual squared off-diagonal contributions.
    """
    hp=H@p
    r=hp-(p@hp)*p
    w=p*p
    R=(T.multiply(T)@w)
    qx=R/np.maximum(w,1.e-100)
    ids=np.argsort(qx)
    i=ids[np.searchsorted(np.cumsum(w[ids]),.5)]
    q=1.5*qx[i]
    a=(q*w)**2/np.maximum((q*w)**2+R**2,1e-220)
    au=np.divide(a*r,p,out=np.zeros_like(r),where=(np.abs(p)>1e-40))
    def trial(t):
        x=-t*au
        return normalized((p-t*(1.-a)*r)*np.exp(x-x.max()))
    def objective(t):
        v=trial(t)
        return v@(H@v)
    grid=np.array([0,.005,.015,.03,.06,.1,.15,.23,.35,.5,.75,1.,1.5])
    vals=[objective(t) for t in grid]
    i=np.argmin(vals)
    low,high=grid[max(0,i-1)],grid[min(i+1,len(grid)-1)]
    opt=minimize_scalar(objective,bounds=(low,high),method="bounded",options={"xatol":1e-8})
    t=opt.x if opt.fun<vals[i] else grid[i]
    v=trial(t)
    return v,t,q

def control(H,m,p,gvec):
    Q=krylov(H,p,2)
    k2=energy(H,Q)
    v,t,q=switch(H,m.T,p)
    ee=plus(H,Q,v)
    fit,g=gutz(H,m.d,p)
    # Alignment is to the projection in the ground subspace, if captured.
    # The ground-space dimension from eigsh is only a lower bound.
    proj=gvec@(gvec.T@p)
    ov=np.linalg.norm(proj)
    bad=abs(p)<1e-12*np.max(abs(p))
    if ov>1e-8:
        y=proj/ov
        sign=(p*y<0)&~bad&(abs(y)>1e-12*np.max(abs(y)))
        flip=np.sum(p[sign]**2)
        tflip=np.sum(y[sign]**2)
        node=np.sum(y[bad]**2)
    else:
        flip=tflip=node=np.nan
    return dict(parent=p@(H@p),K1=energy(H,Q[:,:2]),K2=k2,F=v@(H@v),K2F=ee,
                deltaF=(k2-ee)/m.N,additional_g=g,gutz=fit@(H@fit),
                K2G=k2 if abs(g)<1e-6 else plus(H,Q,fit),time=t,q=q,ov=ov,flip=flip,tflip=tflip,target_on_zeros=node,
                f_on_zeros=np.sum(v[bad]**2),parent_D=p@(m.d*p))

def intervention(m,U,w2,ref,w,v):
    H=m.H(U)
    ground=v[:,np.abs(w-w[0])<1e-8]
    opt,g=gutz(H,m.d,ref)
    assert np.all(np.sign(opt)==np.sign(ref))
    residual=np.linalg.norm(H@ref-(w2+(U-2)*m.d)*ref)
    assert residual<5e-8
    for parent,p in [('U2',ref),('U2g',opt)]:
        yield dict(host=parent,g=(0 if parent=='U2' else g),identity=residual,**control(H,m,p,ground))
