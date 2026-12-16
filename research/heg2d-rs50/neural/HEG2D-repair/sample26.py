# SPDX-License-Identifier: Apache-2.0
"""Direct CPU sampling of the repaired 26-electron neural backflow trial and matched control."""
from pathlib import Path
import time,hashlib
import numpy as np
import baseline as b
import nodebase as nb
import neural as nn
import bf_features as bf
from numba import njit, prange

N,L=b.N,b.L
src=Path('../bf2_frozen.npz')
def params():
    with np.load(src) as a:
        u,c,p,w,bb,amp,bc=[a[k].copy() for k in ('uc','ec','p','w','bb','a','bc')]
    coeff=p[16]
    p[16]=0.
    return u,c,p,w,bb,amp,bc,coeff

@njit(cache=True)
def wave(x,par,gain,limit):
    u,c,p,w,bb,a,bc,coeff=par
    y,j=nb.original_terms(x,u,c,p)
    maxw=0.
    for i in range(N):
        q=.5*coeff*((y[i,0]-x[i,0])**2+(y[i,1]-x[i,1])**2)
        maxw=max(maxw,q)
        v=max(q-limit,0.)
        j+=gain*(q-v+v/np.sqrt(1.+(v/limit)**2))
    q=nn.descriptors(x)
    f,h=bf.features_from_q(x,q)
    sign,log=nb.slater(y+bf.displacement(f,h,bc),j)
    return sign,log+np.sum(np.tanh(q@w+bb)@a),maxw

@njit(cache=True,parallel=True)
def draw(par,seed,gain,chains,draws,burn,stride):
    out=np.empty((chains,draws,55))
    rates=np.zeros((chains,3))
    for k in prange(chains):
        np.random.seed(seed+k)
        x=np.random.random((26,2))
        if k%2:x=.5+.14*(x-.5)
        step=.009
        accepted=0
        s,l,peak=wave(x,par,gain,4.)
        for t in range(burn+stride*draws):
            y=(x+np.random.normal(0.,step,(26,2)))%1.
            sg,ll,m=wave(y,par,gain,4.)
            if np.log(np.random.random())<2*(ll-l):
                x=y
                s,l,peak=sg,ll,m
                if t<burn:accepted+=1
                else:rates[k,0]+=1
            if t%4==3:
                i=np.random.randint(13)
                j=13+np.random.randint(13)
                y=x.copy()
                y[i]=x[j]
                y[j]=x[i]
                sg,ll,m=wave(y,par,gain,4.)
                if np.log(np.random.random())<2*(ll-l):
                    x=y
                    s,l,peak=sg,ll,m
                    if t>=burn:rates[k,1]+=1
            if t<burn and t%100==99:
                step*=np.exp(.5*(accepted/100-.4))
                accepted=0
            if t>=burn and (t+1-burn)%stride==0:
                ix=(t+1-burn)//stride-1
                out[k,ix,:52]=x.ravel()
                out[k,ix,52]=s
                out[k,ix,53]=l
                out[k,ix,54]=peak
        rates[k,2]=step
    return out,rates/np.array([stride*draws,stride*draws/4,1.])

if __name__=='__main__':
    start=time.process_time()
    Path("draws").mkdir(exist_ok=True)
    for key,seed,gain in [('cap',140281,1.),('zero',150281,0.)]:
        y,rates=draw(params(),seed,gain,32,240,3000,24)
        assert np.isfinite(y).all()
        np.savez('draws/repair_'+key+'.npz',y=y,rates=rates,seed=seed,gain=gain)
        print(key,rates.mean(0),y[:,:,54].max(),y[:,:,53].mean(),time.process_time()-start,flush=True)
