"""Generate measured columns. All energies are in spin units, not Pauli units."""
import ctypes as ct
import hashlib
import json
import os
import sys
import time
from pathlib import Path
import numpy as np

def load(n):
    p=Path(f'{n}.npz')
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    assert digest=={96:'c64aa34c89e91156937f3ee63843727e15149aadad0f718a6c213dc97207bded',
                    108:'3274734c3349e0acf21e2dc63ed0250038063a28726787fbcb943ac7c62c70d0'}[n]
    z=dict(np.load(p))
    K=z['K']
    np.testing.assert_equal(K,K.T)
    assert np.all(K.sum(1)==6) and np.all(np.diag(K)==0)
    i,j=np.argwhere(np.triu(K)).T.astype(np.int32,order='C')
    assert len(i)==3*n and np.all(K[i,j]==1)
    group=np.unique(abs(z['f'][i,j]).round(6),return_inverse=True)[1].astype(np.int32)
    assert group.max()==11
    return z,i,j,group,digest

def sample(n,seed,c,count,name):
    assert 'POLY' not in os.environ
    z,i,j,g,digest=load(n)
    lib=ct.CDLL('./action.so')
    I,L,D=ct.c_int,ct.c_long,ct.c_double
    A,B=[np.ctypeslib.ndpointer(t,flags='C_CONTIGUOUS') for t in (np.int32,np.float64)]
    lib.run.argtypes=[I,I,A,A,B,B,B,I,I,L,I,I,I,I,A,B,A,B]
    lib.mixed.argtypes=[I,I,A,A,B,B,A,A,B,I,L,I,I,I,A,B,A,B,A,D]
    lib.run.restype=lib.mixed.restype=None
    t=np.array([z['t'],z['m'],z['q'],z['s'],z['w'],.2,0,z['k']])
    common=[n,len(i),i,j,z['K'][i,j].copy(),z['f'].copy()]
    rng=np.random.default_rng(seed)
    x=np.array([rng.permutation([-1,1]*(n//2)) for _ in range(c)],np.int32)
    # The second half starts from independent permutations of opposite spins
    # on a matching, in addition to the uniform balanced starts.
    # Deterministic greedy disjoint neighboring pairs, then pair any leftovers.
    used=set()
    pairs=[]
    for a,b in zip(i,j):
        if a not in used and b not in used:
            used.update([a,b])
            pairs.append((a,b))
    pairs.extend(np.array(sorted(set(range(n))-used),int).reshape(-1,2))
    a,b=np.array(pairs).T
    x[c//2:,a]=rng.choice([-1,1],size=(c-c//2,n//2))
    x[c//2:,b]=-x[c//2:,a]
    x0=x.copy()
    acc=np.zeros(c)
    start,clock=time.monotonic(),time.process_time()
    lib.run(*common,t,0,c,seed+700,160,1,1,0,x,np.zeros((c,4)),np.empty_like(x),acc)
    assert np.all(acc>0)
    xs=np.zeros((c,count,n),np.int32)
    out=np.full((c,count,52),np.nan)
    stat=np.zeros((c,7))
    lib.mixed(*common,i,j,t,c,seed+900,96,count,2,x,out,xs,stat,g,.05)
    meta=dict(n=n,seed=seed,chains=c,steps=count,sha256=digest,cpu=time.process_time()-clock,
              wall=time.monotonic()-start,host_burn=160,burn=96,thin=2,host_seed=seed+700,bridge_seed=seed+900)
    assert not stat[:,5].any() and np.isfinite(out).all() and np.all(xs.sum(2)==0)
    X,Y=out[...,:25],out[...,25:50]
    # First and second Hamiltonian images by independent exchange sums.
    err=[np.max(abs(X[...,4:16].sum(2)-Y[...,1])),
         np.max(abs(Y[...,1]-X[...,2]-z['m']*X[...,1])),
         np.max(abs(Y[...,2]-z['m']*X[...,2]-X[...,3]-z['w']*X[...,1]))]
    meta.update(errors=err,interpolations=int(stat[:,6].sum()),accepted=stat[:,2:4].sum()/(n*c*count*2))
    print(name,meta,flush=True)
    assert max(err)<1e-5
    with open(name+'.npz','xb') as f:
        np.savez(f,xy=out,xs=xs.astype(np.int8),meta=json.dumps(meta),stat=stat,initial=x0,acc=acc)

if __name__=='__main__':
    sample(*map(int,sys.argv[1:5]),sys.argv[5])
