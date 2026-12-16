# SPDX-License-Identifier: Apache-2.0
"""Independent derivatives of the small-cell trial. Ewald adapted from cell_eval."""
from star13 import *
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from scipy.special import erfc
from functools import lru_cache
def ewald(x,tri,alpha=3.5,soft=None):
    N=x.shape[1]
    ii,jj=np.triu_indices(N,1)
    A,R=geometry(tri)[:2]
    shifts=np.array([(a,b) for a in range(-3,4) for b in range(-3,4)])@A
    rt=np.linalg.norm(shifts,axis=1)
    g=np.array([(a,b) for a in range(10) for b in range(-9,10) if a or b>0])@R.T
    q=np.linalg.norm(g,axis=1)
    w=erfc(np.pi*q/alpha)/q
    g,w=2*np.pi*g[w>1e-17],w[w>1e-17]
    const=N/2*(erfc(alpha*rt[rt>0])/rt[rt>0]).sum()-N*alpha/np.sqrt(np.pi)-N*N*np.sqrt(np.pi)/alpha
    ph=x@g.T
    c,s=np.cos(ph),np.sin(ph)
    u,v=c.sum(1),s.sum(1)
    energy=(u*u+v*v)@w+const
    grad=2*((c*v[:,None]-s*u[:,None])*w)@g
    z=x[:,ii]-x[:,jj]
    z-=np.rint(z@R)@A
    # The omitted real-space tail below 1e-19 is negligible at these Ewald widths.
    disp=z[:,:,None,:]+shifts
    d2=np.einsum('...a,...a->...',disp,disp)
    b,k,l=np.where(d2<(7/alpha)**2)
    r=np.sqrt(d2[b,k,l])
    value=erfc(alpha*r)/r
    slope=-2/np.sqrt(np.pi)*alpha*np.exp(-(alpha*r)**2)
    if soft is not None:
        value-=erfc(soft*r)/r
        slope+=2/np.sqrt(np.pi)*soft*np.exp(-(soft*r)**2)
    energy+=np.bincount(b,value,minlength=len(x))
    if soft is None:return energy
    # Subtract only constants to match the earlier spectral potential convention.
    energy-=const+N*w.sum()
    h=disp[b,k,l]*((slope-value)/r**2)[:,None]
    np.add.at(grad,(b,ii[k]),h)
    np.add.at(grad,(b,jj[k]),-h)
    return energy,grad.reshape(len(x),2*N)

def state(n,tri,r):
    A,R,images,cut,u,eta,p,K,G=config(n,tri,r)
    # Enumerate the entire stencil independently, no sampler pruning.
    images=np.array([(a,b) for a in range(-2,3) for b in range(-2,3)])@A
    ii,jj=np.triu_indices(n,1)
    def one(y):
        x=y.reshape(n,2)
        d=x[ii]-x[jj]
        z=(d-j.round(d@R)@A)[:,None,:]+images
        t=j.minimum(j.linalg.norm(z,axis=2)/cut,1.)
        def radial(c):
            v=0.
            for a in c[::-1]:v=v*t+a
            return v*(t-1)**3
        b=(radial(eta)[:,:,None]*z).sum(1)
        Y=x.at[ii].add(b).at[jj].add(-b)
        t0=Y@K.T
        sign,log=j.linalg.slogdet(j.concatenate([j.ones((n,1)),j.cos(t0),j.sin(t0)],axis=1))
        a=x@G.T
        val=radial(u).sum()+(j.sin(a).sum(0)**2+j.cos(a).sum(0)**2-n)@p
        return sign,log+val
    return one
def fetch(name):
    z=np.load(root/(name+'.npz'))
    return int(z['n']),bool(z['tri']),int(z['r']),z
def evaluate(name):
    n,tri,r,raw=fetch(name)
    L=r*np.sqrt(n*np.pi)
    a=raw['data'].reshape(-1,2*n+2)
    x=a[:,:2*n].copy()
    fn=state(n,tri,r)
    def energy(y):
        log=lambda z:fn(z)[1]
        s,l=fn(y)
        g=jax.grad(log)(y)
        t=-(j.trace(jax.hessian(log)(y))+g@g)/(2*n*L**2)
        return j.concatenate([j.array([s,l,t]),g])
    f=jax.jit(jax.vmap(energy))
    t=np.vstack([np.array(f(v)) for v in np.array_split(x,120)])
    assert np.isfinite(t).all()
    np.testing.assert_array_equal(t[:,0],a[:,-2])
    err=abs(t[:,1]-a[:,-1]).max()
    assert err<1e-7
    v=np.concatenate([ewald(z,tri) for z in np.array_split(x.reshape(-1,n,2),60)])/(n*L)
    e=1e6*(v+t[:,2])
    print(name,'base',e.mean(),e.std(),'error',err,flush=True)
    np.savez_compressed(root/(name+'_energy.npz'),e=e,v=v,g=t[:,3:],error=err)
    jax.clear_caches()
if __name__=='__main__':
    for name in read(sys.argv[1]):evaluate(name)
