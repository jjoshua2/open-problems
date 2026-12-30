# SPDX-License-Identifier: Apache-2.0
"""Rescore actual direct draws with the packaged wavefunction on CPU.

Retain the 32 most extreme energies, 16 largest squared gradients and
16 smallest separations. Keep their original indices and overlapping rows.
"""
import json
import sys
from pathlib import Path
import numpy as np
from precision21 import load,sha,DST,TMP,SRC,N,RS,L

def take(key):
    p=DST/(key+'.npz')
    bank=TMP/(key+'draw0.npz')
    d=json.loads((DST/(key+'draw0.json')).read_bytes())
    assert d['bank']==sha(bank) and d['cfg']['ids'][0]==sha(p)
    assert not d['cfg']['guide'] and d['cfg']['phase']==key
    with np.load(bank,allow_pickle=False) as raw:
        assert json.loads(str(raw['meta']))==d['cfg']
        x,y=raw['x'].reshape(-1,N,2),raw['rows'].reshape(-1,7+2*N)
    assert len(y)==65536 and len(y)==len(x)
    left,right=np.triu_indices(N,1)
    def nearest(a):
        t=a[:,left]-a[:,right]
        t-=L*np.rint(t/L)
        return np.sqrt(np.square(t).sum(2).min(1))
    dist=np.concatenate([nearest(a) for a in np.array_split(x,128)])
    e=y[:,1]
    idx=np.r_[np.argsort(abs(e-np.median(e)))[-32:],np.argsort(y[:,4])[-16:],np.argsort(dist)[:16]]
    return np.ascontiguousarray((x[idx]*RS).reshape(len(idx),-1)),y[idx],dict(indices=idx.tolist(),
        unique=len(set(idx)),r=dist[idx].tolist(),source=d['bank'],original=sha(p),key=key)

def run(keys):
    import jax
    import jax.numpy as jnp
    jax.config.update('jax_enable_x64',True)
    assert jax.default_backend()=='cpu'
    path=SRC/'state.py'
    assert sha(path)=='8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'
    psi=load(path,'frozen_reference').build(json.loads((DST/'instance30.json').read_bytes()))
    @jax.jit
    def signed(p,x):
        sign,l=psi(p,x[None])
        def ratio(z):
            a,v=psi(p,z[None])
            return sign[0]*a[0]*jnp.exp(v[0]-l[0])
        def step(e):
            def first(u):
                return jax.jvp(ratio,(u,),(e,))[1]
            return jax.jvp(first,(x,),(e,))
        g,h=jax.lax.map(step,jnp.eye(2*N))
        return sign[0],l[0],g,-5.e5*h.sum()/N
    for key in keys:
        x,y,a=take(key)
        with np.load(DST/(key+'.npz'),allow_pickle=False) as f:
            p={k:jnp.asarray(f[k]) for k in f}
        s,l,g,t=[np.asarray(v) for v in zip(*(signed(p,z) for z in x))]
        assert t.dtype==g.dtype==np.float64
        dl=l-y[:,5]
        dg=abs(g-y[:,7:]/RS).max(1)
        dt=t-y[:,2]
        q=dict(signs=int((s!=y[:,6]).sum()),dlog=float(abs(dl).max()),relative=float(np.ptp(dl)),
               dgrad=float(dg.max()),dT=float(abs(dt).max()))
        a.update(summary=q,T=t.tolist(),energy=y[:,1].tolist(),kineticError=dt.tolist(),
                 driftError=dg.tolist(),logError=dl.tolist(),jax=jax.__version__,state=sha(path))
        with (DST/(key+'extreme.json')).open('x') as f:
            f.write(json.dumps(a,allow_nan=False)+'\n')
        print(key,q,flush=True)
        assert q['signs']==0 and q['relative']<1.e-7 and q['dgrad']<1.e-6 and q['dT']<.0001

if __name__=='__main__':
    assert __debug__
    run(sys.argv[1:])
