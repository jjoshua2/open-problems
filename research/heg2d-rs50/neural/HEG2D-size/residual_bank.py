# SPDX-License-Identifier: Apache-2.0
"""Incremental Gaussian / amplitude derivatives with fixed backflow and fixed nodes."""
import cell_bank as cb, cell_score as cs, cell26
import star_return as ret
import numpy as np
from residual_lock import folder,save
from base import dot
from response import spectral
import jax,jax.numpy as j
from functools import lru_cache
import sys
@lru_cache(None)
def neural(tri,r):
    _,_,star,beta,*_=cell26.geometry(tri)
    w,bb,a=cell26.params(tri,r,False)[10:13]
    ii,jj=np.triu_indices(26,1)
    h=((ii<13)!=(jj<13)).astype(int)
    def one(y):
        x=y.reshape(26,2)
        ph=2*j.pi*(x[ii]-x[jj])@star.T
        dist=beta*26/(2*j.pi**2)*(1-j.cos(ph)).sum(1)
        qs=.5*j.exp(-.5*((dist[:,None]-cell26.nn.CENTERS)/cell26.nn.WIDTHS)**2)
        Q=j.zeros((26,2,6)).at[ii,h].add(qs).at[jj,h].add(qs).reshape(26,12)
        return j.sum(j.tanh(Q@w+bb)@a)
    return jax.jit(jax.vmap(jax.value_and_grad(one)))
def extra(x,tri,r):
    a,b=ret.profile(x,tri,r)
    c,d=map(np.asarray,neural(tri,r)(x.reshape(len(x),52)))
    return np.column_stack([a,c]),np.stack([b,d],axis=2)
def arm(m,r):
    return np.pad(spectral,(0,6)) if m==8 else cb.vector(r,m,'old' if m==16 else 'fit')[:10]
def part(x,u,tri,r,m):
    F,B=extra(x,tri,r)
    v=arm(m,r)
    feat,columns=cb.features(x,tri,r)
    A=columns[:,:,:10]@v
    R=np.concatenate([(u+A)[:,:,None],B],axis=2)
    y=x.copy()
    ld=np.zeros(len(x))
    for i in range(m):
        d,H,_=cb.tensor(tri)(y,np.zeros_like(u))
        J=np.eye(52)+H/8
        sg,lg=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=lg
        R=np.linalg.solve(J,R)
        y+=d.reshape(y.shape)/8
    s=1.e6/(52*26*np.pi*r*r)
    mul=lambda a,b:np.einsum('ni,nij->nj',a,b)
    L=2*s*(mul(R[:,:,0],R[:,:,1:])-mul(u,B))
    K=s*(R[:,:,1:].transpose(0,2,1)@R[:,:,1:])
    return np.column_stack([F,L,K[:,0,0],K[:,0,1],K[:,1,1],ld,feat[:,:10]@v])
def checks(x,tri,r,m):
    pts=x[::80][:8]
    center=cell26.geometry(tri)[0].sum(0)/2
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(center+scales[:,None,None,None]*(pts-center)).reshape(-1,26,2)
    p=cell26.params(tri,r,False)
    def log(par):return np.array([cell26.wave(z,par)[1] for z in y])
    base=log(p)
    F,B=extra(y,tri,r)
    q=cell26.geometry(tri)[-1]*4*np.pi/26
    w=np.where(q<14.5*4*np.pi/26,-ret.strengths(r)['time']*np.exp(-q/4)/26,0.)
    v=list(p)
    v[6]=v[6]+w
    v[12]=0*v[12]
    # Replace the existing wave parameters to reproduce the two external factors.
    err=abs(log(tuple(v))-base-F[:,0]+F[:,1]).max()
    dx=np.random.default_rng(134).normal(size=pts.shape)/10
    diff=(extra(pts+1.e-6*dx,tri,r)[0]-extra(pts-1.e-6*dx,tri,r)[0])/2.e-6
    grad=abs(diff-np.einsum('nij,ni->nj',B[:8],dx.reshape(8,52))).max()
    assert max(err,grad)<1.e-6
    log0=2*(base+cb.features(y,tri,r)[0][:,:10]@arm(m,r))
    for i in range(m):
        d,H,_=cb.tensor(tri)(y,np.zeros((len(y),52)))
        sg,lg=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        log0+=lg
        y+=d.reshape(y.shape)/8
    z=np.column_stack([log0,2*F]).reshape(-1,8,3)
    p=z[1:]-z[:1]
    p[:,:,0]+=52*np.log(scales[1:,None])
    return dict(equiv=err,gradient=grad),p.reshape(-1,3)
def key(m):return {8:'s8_8',16:'16_old',24:'24_fit'}[m]
def make(name,m):
    tri,r,rows,sh,_,_=cb.source(name)
    x,u=cb.positions(rows.reshape(-1,106),26)
    t=np.vstack([part(x[i:i+32],u[i:i+32],tri,r,m) for i in range(0,len(x),32)])
    errors,p=checks(x,tri,r,m)
    z=np.load(cb.root/(name+'_arms.npz'))[key(m)]
    # Verify saved intercept weights, then compare with the independent earlier full run.
    pred=t[:,7]+2*t[:,8]-2*sh.ravel()
    errors['weight']=abs(pred-z[:,:,0].ravel()).max()
    assert errors['weight']<1.e-8
    prev=ret.root/(name+'_return.npz')
    if prev.exists():
        target=np.load(prev)[key(m)+'_full'].reshape(-1,2)
        errors['prior']=abs(z.reshape(-1,2)+np.column_stack([2*t[:,0],t[:,2]+t[:,4]])-target).max()
        assert errors['prior']<1.e-7
    tag=name+'_'+str(m)
    np.savez_compressed(folder/(tag+'.npz'),terms=t[:,:7].reshape(24,80,7),pressure=p)
    print(tag,errors,np.std(t[:,:2],axis=0),flush=True)
    save(folder/(tag+'_checks.json'),errors)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        name,m=arg.split(':')
        make(name,int(m))
