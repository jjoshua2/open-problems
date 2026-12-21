"""Portable sign and log amplitude. Input one (54,3) configuration in units of rs."""
from itertools import product
from pathlib import Path
import json,numpy as np
def weights(r,stage='post'):
    if r not in (30,90):raise ValueError('choose 30 or 90')
    def read(tag):
        return json.loads((Path(__file__).resolve().parent/'data'/(tag+'54_'+str(int(r))+'.json')).read_text())
    if stage=='initial':a=read('fluid')['traj'][0]
    elif stage=='amplitude':a=read('fluid')['traj'][-1]
    elif stage=='node':a=read('nodes')
    elif stage=='post':a=read('nodes')['amp']
    elif stage=='second':a=read('again')
    else:raise ValueError(stage)
    return np.asarray(a['params'],dtype=float)
waves=np.array(sorted((w for w in product(range(-3,4),repeat=3)
     if 0<sum(t*t for t in w)<=14 and w>(0,0,0)),key=lambda w:sum(t*t for t in w)))
sq=(waves**2).sum(-1)
shell=np.searchsorted(np.unique(sq),sq)
def apply(xp,x,p,r):
    n=54;L=(4*np.pi*n/3)**(1/3);k=2*np.pi/L
    assert x.shape==(54,3)
    i,j=np.triu_indices(n,1);S=xp.asarray(np.where(np.arange(n)<27,1.,-1.))
    s=S[:,None]*S[None,:]
    d=x[:,None,:]-x[None,:,:];d=d-L*xp.round(d/L)
    a=xp.sqrt(xp.sum(d*d,axis=-1)+xp.eye(n))
    c=p[40]/r
    def poly(off,parity):
        v=p[off:off+8]
        if off<16:
            t=(3*c*c*v[0]*r**3-r/(4 if parity else 2))/c**3
            u=[v[0]*r**3,t]+[v[j]*r**(4+j) for j in range(1,8)]
        else:u=[v[j]*r**(3+j) for j in range(8)]
        y=u[-1]
        for t in u[-2::-1]:y=a*y+t
        return xp.minimum(0.,a-c)**3*y
    U=xp.where(s>0,poly(0,True),poly(8,False))
    eta=xp.where(s>0,poly(16,True),poly(24,False))
    Y=x+xp.sum(eta[:,:,None]*d+(p[67]+s*p[68])[:,:,None]*xp.sin(k*d)/k,axis=1)
    wt=xp.asarray(waves)*k
    q=x@wt.T
    ans=xp.sum(U[i,j])
    for v,b in [(xp.ones(n),41),(S,54)]:
        h=(v@xp.cos(q))**2+(v@xp.sin(q))**2-n
        ans=ans+xp.sum(h*p[b+shell])
    sign=1.
    for X in (Y[:27],Y[27:]):
        z=X@wt[:13].T
        m=xp.concatenate([xp.ones((27,1)),xp.cos(z),xp.sin(z)],axis=1)
        sig,log=xp.linalg.slogdet(m);sign=sign*sig;ans=ans+log
    return sign,ans
