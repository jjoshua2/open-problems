"""Is the common smoothing scale stationary? Change the two legs independently."""
import numpy as np
from pathlib import Path
import time
from edges import hop
from raw_response import sampler

def transform(d,a,b):
    lx,ly=map(int,d['lattice'])
    eps=-2*(np.cos(2*np.pi*np.arange(lx)[:,None]/lx)+np.cos(2*np.pi*np.arange(ly)/ly))
    mu=np.sort(eps.ravel())[int(d['N'])//2]
    g0=np.fft.ifft2(np.exp(-a*np.maximum(eps-mu,0))).real
    p,q=np.indices((lx,ly)).reshape(2,-1)
    g=g0[p[:,None]-p,q[:,None]-q][None]
    v=d['Phi'].reshape(2,lx,ly,-1)
    u=np.fft.fft2(v,axes=(1,2))*np.exp(b*np.minimum(eps-mu,0))[None,:,:,None]
    z=np.fft.ifft2(u,axes=(1,2)).real.reshape(d['bPhi'].shape)
    return dict(d,g=g,bPhi=z)
def source(ly,seed,d):
    k=f'{ly}_{seed}_'
    if seed==933:
        z=np.load(k+'freshstarts.npz')
        X,rows,m=[z[p] for p in ('X','rows','m')]
    else:
        z=np.load('runs.npz')
        X,rows,m=[z[k+p] for p in ('x_X','edge_rows','edge_m')]
    Y,chk=hop(X[rows,np.arange(X.shape[1])],d['nn'],seed+10000)
    assert np.array_equal(m,chk)
    return np.concatenate([X,Y])

def generate(ly):
    d=sampler.load(ly)
    t=time.time()
    dd=transform(d,.4,.4)
    for k in ['g','bPhi']:np.testing.assert_allclose(dd[k],d[k],atol=1.e-12)
    data={}
    seeds=[701,735,791,933]
    for a,b in [(.37,.37),(.43,.43),(.37,.43),(.43,.37),(.4,.4)]:
        st=sampler.State(transform(d,a,b))
        for seed in (seeds if (a,b)!=(.4,.4) else [933]):
            X=source(ly,seed,d)
            r=np.stack([st.shift(X,i,False)[...,2] for i in range(8 if ly==16 else 1)],-1)
            data[f'{seed}_{a}_{b}']=r
            print(ly,seed,a,b,'median',np.median(r[...,0]),'wall',time.time()-t,flush=True)
        np.savez_compressed(f'smooth{ly}',**data)
if __name__=='__main__':
    for ly in [32,16]:generate(ly)
