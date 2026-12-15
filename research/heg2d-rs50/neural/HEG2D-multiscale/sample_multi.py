# SPDX-License-Identifier: Apache-2.0
"""Sample the full fitted state using reversible spin-refit proposals followed by an exact block acceptance."""
from triads import *
from sample_modes import wave, exchange, load, observables
from numba import njit,prange
from spin_flow import k,mask,counts,norm
import time,os
os.environ['NUMBA_NUM_THREADS']='7'
K,S,(C1,C2,C3),starts,sizes=select(range(len(keys)))
weights=np.repeat(np.load('models.npz')['all']/sizes,sizes)
K=np.ascontiguousarray(K)
D=P[:8]
T=mask@(P[8:]/counts)/norm/N
amp=mask@D
@njit(cache=True)
def logweight(x):
    rho=np.ones(len(K)+1,dtype=np.complex128)
    for m in range(len(K)):
        r=0j
        for i in range(26):
            a=K[m,0]*x[i,0]+K[m,1]*x[i,1]
            r+=S[m,i]*complex(np.cos(a),np.sin(a))
        rho[m]=r
    f=0.
    for i in range(len(weights)):
        f+=weights[i]*(rho[C1[i]]*rho[C2[i]]*rho[C3[i]]).real
    A=np.eye(52)
    for m in range(len(k)):
        a=x[:,0]*k[m,0]+x[:,1]*k[m,1]
        c=spin*np.cos(a)
        s=spin*np.sin(a)
        f+=amp[m]*((s.sum()**2+c.sum()**2)/26.-1.)
        for i in range(26):
            for j in range(i):
                v=T[m]*(s[i]*s[j]+c[i]*c[j])
                for u in range(2):
                    for t in range(2):
                        b=v*k[m,u]*k[m,t]
                        A[2*i+u,2*i+t]+=b
                        A[2*j+u,2*j+t]+=b
                        A[2*i+u,2*j+t]-=b
                        A[2*j+u,2*i+t]-=b
    sign,ld=np.linalg.slogdet(A)
    if sign<=0:raise ValueError
    return 2*f+ld
@njit(cache=True,parallel=True)
def sample(seeds,starts,state,n,burn):
    out=np.empty((len(seeds),n,106))
    rates=np.zeros((len(seeds),3))
    for i in prange(len(seeds)):
        np.random.seed(seeds[i])
        x=starts[i].copy()
        log=wave(x,state)[1]
        lw=logweight(x)
        for it in range(n*3+burn):
            y=x.copy()
            l=log
            for j in range(18):
                if 5<=j<13:
                    z=exchange(y)
                else:
                    z=(y+np.random.normal(0.,.0064,(26,2)))%1.
                q=wave(z,state)[1]
                if np.log(np.random.random())<2*(q-l):
                    y=z
                    l=q
                    if it>=burn:rates[i,int(5<=j<13)]+=1
            t=logweight(y)
            if np.log(np.random.random())<t-lw:
                x=y
                log=l
                lw=t
                if it>=burn:rates[i,2]+=1
            if it>=burn and (it-burn)%3==2:
                e,g=observables(x,state)
                out[i,(it-burn)//3,0]=e
                out[i,(it-burn)//3,1]=lw
                out[i,(it-burn)//3,2:54]=x.ravel()
                out[i,(it-burn)//3,54:]=g
    return out,rates/np.array([n*30.,n*24.,n*3.])
if __name__=='__main__':
    s0=time.time()
    y=np.load("fixture.npz")["y"]
    v=np.load("fixture.npz")["v"]
    np.testing.assert_allclose([logweight(x) for x in y[:64]],v[:64],rtol=0,atol=1e-12)
    print('weight check',time.time()-s0,flush=True)
    for seed,b in [(643511,310052),(643512,685120),(643631,310052),(643632,685120),(643751,310052),(643752,685120)]:
        state=tuple(load(OUT/f'low_spin_{b}.npz').values())
        rng=np.random.default_rng(seed)
        st=time.time()
        a,r=sample(rng.integers(1,2**31-1,24),rng.random((24,26,2)),state,400,1000)
        assert np.isfinite(a).all()
        np.savez_compressed(f'response2/{seed}.npz',a=a,rates=r,base=b)
        print(seed,r.mean(0),a[:,:,0].mean(),time.time()-st,flush=True)
