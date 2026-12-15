# SPDX-License-Identifier: Apache-2.0
"""Direct Metropolis sampling of the tuned Gaussian through its pullback density."""
from sample_multi import *
import geometry_fields as gf
from ctypes import CDLL,c_void_p,c_int,c_double
import json
from tune_replay import vary
from pathlib import Path
here=Path('evolve')
alpha=json.loads(Path('response2/tune.json').read_text())['scale']
wk=gf.K
ix=np.ascontiguousarray(gf.abc.T,dtype=np.int32)
coef=np.repeat(gf.p/(12*gf.scale*gf.sizes),gf.sizes)
ac=np.repeat(3*gf.amp/gf.sizes,gf.sizes)
assert wk.flags.c_contiguous and len(wk)<128 and ix.shape==(len(coef),3)
add=CDLL(str((here/'weight.so').resolve())).add_weight
add.argtypes=[c_void_p,c_int,c_int]+[c_void_p]*4+[c_double]
add.restype=c_double
@njit
def extra(x):
    y=x.copy()
    for m in range(len(k)):
        a=x[:,0]*k[m,0]+x[:,1]*k[m,1]
        c=spin*np.cos(a)
        s=spin*np.sin(a)
        val=T[m]*(s*c.sum()-c*s.sum())
        y[:,0]+=val*k[m,0]
        y[:,1]+=val*k[m,1]
    val=add(y.ctypes.data,len(wk),len(ix),wk.ctypes.data,ix.ctypes.data,coef.ctypes.data,ac.ctypes.data,alpha)
    if not np.isfinite(val):raise ValueError
    return val
@njit(parallel=True)
def draw(seeds,initial,state,n,burn):
    out=np.empty((len(seeds),n,107))
    rates=np.zeros((len(seeds),4))
    for i in prange(len(seeds)):
        np.random.seed(seeds[i])
        x=initial[i].copy()
        log=wave(x,state)[1]
        lw=logweight(x)
        le=extra(x)
        for it in range(n*2+burn):
            y=x.copy()
            l=log
            # Two identical reversible palindromes, each with 10 moves and 8 spin exchanges.
            for j in range(36):
                flip=5<=j%18<13
                z=exchange(y) if flip else (y+np.random.normal(0.,.0064,(26,2)))%1.
                q=wave(z,state)[1]
                if np.log(np.random.random())<2*(q-l):
                    y=z
                    l=q
                    if it>=burn:rates[i,int(flip)]+=1
            t=logweight(y)
            if np.log(np.random.random())<t-lw:
                if it>=burn:rates[i,2]+=1
                h=extra(y)
                if np.log(np.random.random())<h-le:
                    x=y
                    log=l
                    lw=t
                    le=h
                    if it>=burn:rates[i,3]+=1
            if it>=burn and (it-burn)%2==1:
                e,g=observables(x,state)
                j=(it-burn)//2
                out[i,j,0]=e
                out[i,j,1]=lw
                out[i,j,2:54]=x.ravel()
                out[i,j,54:106]=g
                out[i,j,106]=le
    return out,rates/np.array([40.*n,32.*n,2.*n,2.*n])
if __name__=='__main__':
    data=np.load('response2/643511.npz')['a'][:,:4,2:54].reshape(-1,26,2)
    expected=vary(dict(np.load('response2/gauss643511.npz')),alpha)[:,:4,0].ravel()
    np.testing.assert_allclose([extra(x) for x in data],expected,rtol=0,atol=1e-10)
    start=time.time()
    z=[extra(x) for x in data]
    print('target verified, cost per proposal', (time.time()-start)/len(z),flush=True)
    for s,b in [(644011,310052),(644012,685120)]:
        state=tuple(load(OUT/f'low_spin_{b}.npz').values())
        rng=np.random.default_rng(s)
        a,r=draw(rng.integers(1,2**31-1,24),rng.random((24,26,2)),state,400,600)
        assert np.isfinite(a).all()
        np.savez_compressed(here/f'{s}.npz',a=a[:,:,:106],extra=a[:,:,106],rates=r,base=b)
        print(s,r.mean(0),time.time()-start,flush=True)
