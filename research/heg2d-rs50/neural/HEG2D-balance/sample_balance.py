# SPDX-License-Identifier: Apache-2.0
"""Direct Coulomb 5 samples and compact/Coulomb 5 bridge."""
from sample_multi import *
import geometry_fields as gf
from ctypes import CDLL,c_void_p,c_int,c_double
import json
from tune_replay import vary
from pathlib import Path
from surrogate import basis
from laws import table,tau,L
here=Path('balance')
alpha=json.loads(Path('response2/tune.json').read_text())['scale']
wk=gf.K
ix=np.ascontiguousarray(gf.abc.T,dtype=np.int32)
coef=np.repeat(gf.p/(12*gf.scale*gf.sizes),gf.sizes)
ac=np.repeat(3*gf.amp/gf.sizes,gf.sizes)
assert wk.flags.c_contiguous and len(wk)<128 and ix.shape==(len(coef),3)
add=CDLL(str((here/'target.so').resolve())).contrast_log
add.argtypes=[c_void_p,c_int,c_int]+[c_void_p]*4+[c_void_p]*3+[c_double,c_double,c_void_p,c_double,c_double]
add.restype=c_double
offset=np.array(json.loads(Path("evolve/split.json").read_text())["a"])
import sys
d=json.loads((Path('coupled')/'compressed.json').read_text())
assert d['n']==3
motion=np.array(d['p'])
pa=np.array(d['pars']['motion']['a'])
ang=d['pars']['motion']['weight']
@njit
def extra(x,bridge):
    y=x.copy()
    for m in range(len(k)):
        a=x[:,0]*k[m,0]+x[:,1]*k[m,1]
        c=spin*np.cos(a)
        s=spin*np.sin(a)
        val=T[m]*(s*c.sum()-c*s.sum())
        y[:,0]+=val*k[m,0]
        y[:,1]+=val*k[m,1]
    val=add(y.ctypes.data,len(wk),len(ix),wk.ctypes.data,ix.ctypes.data,coef.ctypes.data,ac.ctypes.data,offset.ctypes.data,motion.ctypes.data,pa.ctypes.data,ang,bridge,table.ctypes.data,tau,L)
    if not np.isfinite(val):raise ValueError
    return val
@njit(parallel=True)
def draw(seeds,initial,state,n,burn,bridge,coef):
    out=np.empty((len(seeds),n,107))
    rates=np.zeros((len(seeds),3))
    for i in prange(len(seeds)):
        np.random.seed(seeds[i])
        x=initial[i].copy()
        log=wave(x,state)[1]
        # Initialize away from close contacts before using the fitted proposal.
        for j in range(500):
            z=(x+np.random.normal(0.,.009,(26,2)))%1.
            l=wave(z,state)[1]
            if np.log(np.random.random())<2*(l-log):
                x=z
                log=l
        lw=logweight(x)
        le=extra(x,bridge)
        guide=basis(x)@coef
        for it in range(n*2+burn):
            y=x.copy()
            l=log
            approx=guide
            # A palindrome and its square are reversible for the guided density.
            for j in range(36):
                flip=5<=j%18<13
                z=exchange(y) if flip else (y+np.random.normal(0.,.0064,(26,2)))%1.
                q=wave(z,state)[1]
                val=basis(z)@coef
                if np.log(np.random.random())<2*(q-l)+val-approx:
                    y=z
                    l=q
                    approx=val
                    if it>=burn:rates[i,int(flip)]+=1
            t=logweight(y)
            h=extra(y,bridge)
            if np.log(np.random.random())<(t+h-approx)-(lw+le-guide):
                x=y
                log=l
                lw=t
                le=h
                guide=approx
                if it>=burn:rates[i,2]+=1
            if it>=burn and (it-burn)%2==1:
                e,g=observables(x,state)
                j=(it-burn)//2
                out[i,j,0]=e
                out[i,j,1]=lw
                out[i,j,2:54]=x.ravel()
                out[i,j,54:106]=g
                out[i,j,106]=le
    return out,rates/np.array([40.*n,32.*n,2.*n])
direct_ids=[648011,648012]
bridge_ids=[648113,648114]
if __name__=='__main__':
    start=time.time()
    for s in ([648221,648222] if '--eight' in sys.argv else direct_ids+bridge_ids):
        b=310052 if s%2 else 685120
        state=tuple(load(OUT/f'low_spin_{b}.npz').values())
        rng=np.random.default_rng(s)
        mix=2 if s>648200 else int(s in bridge_ids)
        coeff=np.load(here/'guide.npz')['A'][:,min(mix,1)].copy()
        a,r=draw(rng.integers(1,2**31-1,24),rng.random((24,26,2)),state,400,1000,float(mix),coeff)
        assert np.isfinite(a).all()
        np.savez_compressed(here/f'{s}.npz',a=a[:,:,:106],extra=a[:,:,106],rates=r,base=b,mix=mix)
        print(s,r.mean(0),time.time()-start,flush=True)
