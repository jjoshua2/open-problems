# SPDX-License-Identifier: Apache-2.0
"""Training-only curvature regularizer for a compressed pair in a periodic cell."""
from pathlib import Path
import numpy as np

H=.004
TARGET=250.
STRENGTH=.25

def neighbors(engine,x,h):
    """Relative-coordinate steps at fixed mass center, position input/output in bohr."""
    n,d=engine.n,engine.dim
    u=x.reshape(-1,n,d)/engine.rs
    sep=engine.cell.nearest(u[:,:,None]-u[:,None])[1]
    sep[:,np.arange(n),np.arange(n)]=np.inf
    rows=np.arange(len(x))
    i,j=np.unravel_index(sep.reshape(len(x),-1).argmin(1),(n,n))
    step=np.concatenate([np.eye(d),-np.eye(d)])*(.5*h*engine.rs)
    y=np.repeat(x[:,None,:],2*d,axis=1).reshape(len(x),2*d,n,d)
    y[rows,:,i]+=step[None]
    y[rows,:,j]-=step[None]
    return y.reshape(-1,n*d)

def partial(engine,p,x,h=H,tangent=True):
    """Finite-difference pair kinetic in microhartree per particle and its parameter Jacobian."""
    assert 0<h<.05 and x.dtype==np.float64
    a=np.concatenate([x,neighbors(engine,x,h)])
    l,s,_,o=engine.run(p,a,2 if tangent else 0)
    m,d=len(x),2*engine.dim
    assert np.all(abs(s)==1)
    w=np.exp(l[m:].reshape(m,d)-l[:m,None])*(s[m:].reshape(m,d)*s[:m,None])
    scale=-1.e6/(engine.n*engine.rs**2*h**2)
    term=scale*(w-1).sum(1)
    if not tangent:
        return term
    mat=scale*np.einsum('ij,ijk->ik',w,o[m:].reshape(m,d,-1)-o[:m,None,:])
    assert np.isfinite(mat).all()
    return term,mat

class RelativeWall:
    def __init__(self,strength=STRENGTH):
        assert strength>=0
        self.strength=strength
        self.rows=[]

    def update(self,engine,p,x,med,free,sc,M,f,it,log=True):
        if not self.strength:
            return
        e,_,_,_,g2=engine.energy(p,x)
        err=(e-med)*(1.e6/engine.n)
        # Freeze weights during one Gauss-Newton solve. No energy samples
        # are clipped or reweighted at measurement time.
        wt=1./(1.+(err/750.)**2+(g2/(engine.n*100.))**2)
        _,jac=partial(engine,p,x)
        raw=engine.flat(p)[free]
        w=np.sqrt(wt)/TARGET
        self.rows=self.rows[-4:]+[(jac[:,free]*w[:,None],w*err,raw)]
        R=np.vstack([J for J,_,_ in self.rows])/sc
        b=np.concatenate([z+J@(raw-u) for J,z,u in self.rows])
        gain=self.strength*1.e-6*engine.n/len(b)
        assert np.isfinite(R).all() and np.isfinite(b).all()
        M+=gain*(R.T@R)
        f-=gain*(R.T@b)
        if log:
            print('relative',it,*np.quantile(abs(err),[.5,.9,1]),np.mean(wt),
                  self.strength*np.mean(b*b),flush=True)
        return R,b,gain

def patch(src,dest,strength=STRENGTH):
    # Run a disposable copy in the training directory. Keep the base
    # trainer, native code, file format and packaged evaluator unchanged.
    s=Path(src).read_text()
    before='    P = len(free)\n'
    after='            f -= cost * R.T @ np.concatenate([v for _, v in wall])\n'
    assert s.count(before)==s.count(after)==1
    s=s.replace(before,before+'    from pairwall import RelativeWall\n'
        +'    penalty = RelativeWall('+repr(strength)+')\n')
    s=s.replace(after,after+
        '            penalty.update(E, p, z, med, free, sc, M, f, it)\n')
    Path(dest).write_text(s)
