# SPDX-License-Identifier: Apache-2.0
"""Smooth input log-amplitude directions on the 26-source trial."""
from base import *
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as j
from functools import lru_cache
from size_eval import delta_fn
import mode_bank as mb
from verify_state import build as wrap
from size_checks import build_base
import wave_state, wave_forecast as wf

widths=[.45,.7,1.,1.45,2.,3.]
labels=['pair'+str(w) for w in widths]+['spin'+str(w) for w in widths]+[a+str(w) for a in ('scalar','vector','shear','magnetic') for w in [.8,1.3,2.]]+['q'+str(i) for i in range(8)]
def local(k):
    n,r,up,L=box(k)
    sig=j.where(j.arange(n)<up,1.,-1.)
    m=sig[:,None]*sig[None,:]
    def smooth(q):
        y=q.reshape(n,2)
        phase=j.pi*(y[:,None]-y[None,:])
        z=(L/(r*j.pi))**2*j.sum(j.sin(phase)**2,axis=-1)
        t=j.exp(-z[:,:,None]/j.array(widths)**2)*(1-j.eye(n))[:,:,None]
        pair=.5*t.sum((0,1))
        spin=.5*(t*m[:,:,None]).sum((0,1))
        a=j.array([.8,1.3,2.])
        c=j.exp(-z[:,:,None]/a**2)*(1-j.eye(n))[:,:,None]
        v=L/(2*r*j.pi)*j.sin(2*phase)
        vx,vy=v[:,:,0,None]/a,v[:,:,1,None]/a
        def square(*args):
            u=sum((c*x).sum(1)**2 for x in args)
            return (u/(1+u/4)).sum(0)
        return j.concatenate([pair,spin,square(1),square(vx,vy),
                              square(vx*vx-vy*vy,2*vx*vy),square(m[:,:,None])])
    return smooth
@lru_cache(None)
def jets(k):
    fn=local(k)
    def get(x):
        f,p=jax.vjp(fn,x.ravel())
        return f,jax.vmap(lambda a:p(a)[0])(j.eye(len(f))).T
    return jax.jit(jax.vmap(get))
def basis(x,k):
    a,b=map(np.asarray,jets(k)(x))
    n=box(k)[0]
    f,g=delta_fn(dict(enumerate(np.eye(8)/n)),np.zeros(8))(x,k)
    return np.column_stack([a,f]),np.concatenate([b,g],axis=-1)

def profile(k):return np.array([1.,0.,0.,.25,0. if box(k)[0]==box(k)[2] else -1/48])
def data(k,raw):
    n,r,up,L=box(k)
    x,u=positions(raw,n)
    scale=1e6/(2*n*L**2)
    t=tau50*(r/50)**1.5
    p=1+r/20
    f,g,v=mb.changes(x,k,np.zeros(8))
    B=profile(k)
    a,b=basis(x,k)
    y=x.copy()
    for i in range(8):
        d,h=fields(y,np.zeros_like(u),n/26)[2:4]
        if i==0:
            grad=u-p*t*v-L**2/(p*t)*mul(h,d)-gauss(x,L,up,r/4)[1]+g@B
            R=np.concatenate([grad[:,:,None],b],axis=-1)
        J=np.eye(2*n)+h/8
        assert (np.linalg.slogdet(J)[0]>0).all()
        R=np.linalg.solve(J,R)
        y+=d.reshape(y.shape)/8
    grad=R[:,:,0]+gauss(y,L,up,r/4)[1]
    G=R[:,:,1:]
    lin=2*scale*(np.einsum('ni,nij->nj',grad,G)-np.einsum('ni,nij->nj',u,b))
    gram=scale*(G.transpose(0,2,1)@G)
    return a,lin,gram
def source(path,k):
    raw=np.load(Path(path,k+'.npz'))['rows']
    x=raw.reshape(-1,raw.shape[-1])
    t=[data(k,x[i:i+32]) for i in range(0,len(x),32)]
    return [np.vstack(v) for v in zip(*t)]
def response(z,a,l,h):
    b=z.reshape(-1,2)
    w=weights(b[:,0])
    e=b[:,1]
    d=w@l+2*(w*(e-w@e))@a
    H=np.einsum('i,ijk->jk',w,h)
    return d,H
def cost(z,a,l,h,b):
    return z+np.column_stack([2*a@b,l@b+(h@b*b).sum(1)]).reshape(z.shape)
